//! Rustaroo reference selection over immutable, finalized Rustaroo families.
//!
//! The sequence policy and evidence helpers are ported from Rustaroo revision
//! 6b09ae5a5a401003b6a24195132c15524109e965. See LICENSE.rustaroo.
//! Nothing in this module constructs, cleans, filters, or mutates a pangenome.

mod align;
mod evidence;
pub(crate) mod fxhash;
mod genetic_code;
mod model;
mod reference;
mod synteny;
#[cfg(test)]
mod tests;

use self::evidence::{alleles_of, cluster_reps, joined_allele, joined_models, membership_loci};
use self::fxhash::{HashMap as FxMap, HashSet as FxSet};
use self::genetic_code::{is_intact, translate, uppercase_dna_into_bytes};
use self::model::{Call, Pools};
use self::reference::{choose_reference, Allele, Choice, OtherGenes};
use crate::line_reader::LineReader;
use crate::network::{GeneEdge, GeneNode, Graph};
use crate::prokka::gff_cds;
use anyhow::{bail, Context, Result};
use petgraph::graph::NodeIndex;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::fs::File;
#[cfg(test)]
use std::io::BufReader;
use std::io::{BufWriter, Write};
use std::path::Path;

pub struct Member {
    id: Box<str>,
    sample: u32,
    cluster: u32,
    scaffold: u32,
    annotation: Box<str>,
    dna: u32,
    refound: bool,
    location: Option<Location>,
}

#[inline]
fn hash_bytes(bytes: &[u8]) -> usize {
    use std::hash::{BuildHasher, Hasher};
    let mut h = self::fxhash::FxBuildHasher::default().build_hasher();
    h.write(bytes);
    h.finish() as usize
}

/// Single-copy string interner: stores each unique String once in items and
/// indexes it with a compact 4-byte/slot open-addressed table (no cloned keys).
struct StrPool {
    items: Vec<String>,
    table: Vec<u32>,
}

impl StrPool {
    fn new() -> Self {
        Self {
            items: Vec::new(),
            table: Vec::new(),
        }
    }

    fn grow(&mut self) {
        let new_cap = (self.table.len() * 2).max(64);
        let mask = new_cap - 1;
        let mut table = vec![0u32; new_cap];
        for (idx, item) in self.items.iter().enumerate() {
            let mut pos = hash_bytes(item.as_bytes()) & mask;
            while table[pos] != 0 {
                pos = (pos + 1) & mask;
            }
            table[pos] = (idx as u32) + 1;
        }
        self.table = table;
    }

    #[inline]
    fn intern_str(&mut self, value: &str) -> Result<u32> {
        if self.items.len() * 3 >= self.table.len() * 2 {
            self.grow();
        }
        let mask = self.table.len() - 1;
        let mut pos = hash_bytes(value.as_bytes()) & mask;
        loop {
            let slot = self.table[pos];
            if slot == 0 {
                let id = u32::try_from(self.items.len()).context("Reference intern pool overflow")?;
                let mut owned = String::with_capacity(value.len());
                owned.push_str(value);
                self.items.push(owned);
                self.table[pos] = id + 1;
                return Ok(id);
            }
            if self.items[(slot - 1) as usize] == value {
                return Ok(slot - 1);
            }
            pos = (pos + 1) & mask;
        }
    }

    #[inline]
    fn intern_owned(&mut self, value: String) -> Result<u32> {
        if self.items.len() * 3 >= self.table.len() * 2 {
            self.grow();
        }
        let mask = self.table.len() - 1;
        let mut pos = hash_bytes(value.as_bytes()) & mask;
        loop {
            let slot = self.table[pos];
            if slot == 0 {
                let id = u32::try_from(self.items.len()).context("Reference intern pool overflow")?;
                self.items.push(value);
                self.table[pos] = id + 1;
                return Ok(id);
            }
            if self.items[(slot - 1) as usize] == value {
                return Ok(slot - 1);
            }
            pos = (pos + 1) & mask;
        }
    }

    fn into_items(self) -> Vec<String> {
        self.items
    }
}

/// Single-copy byte-slice interner for protein sequences (no cloned Vec<u8> keys).
struct BytesPool {
    items: Vec<Vec<u8>>,
    table: Vec<u32>,
}

impl BytesPool {
    fn new() -> Self {
        Self {
            items: Vec::new(),
            table: Vec::new(),
        }
    }

    fn grow(&mut self) {
        let new_cap = (self.table.len() * 2).max(64);
        let mask = new_cap - 1;
        let mut table = vec![0u32; new_cap];
        for (idx, item) in self.items.iter().enumerate() {
            let mut pos = hash_bytes(item) & mask;
            while table[pos] != 0 {
                pos = (pos + 1) & mask;
            }
            table[pos] = (idx as u32) + 1;
        }
        self.table = table;
    }

    #[inline]
    fn intern_owned(&mut self, value: Vec<u8>) -> Result<u32> {
        if self.items.len() * 3 >= self.table.len() * 2 {
            self.grow();
        }
        let mask = self.table.len() - 1;
        let mut pos = hash_bytes(&value) & mask;
        loop {
            let slot = self.table[pos];
            if slot == 0 {
                let id = u32::try_from(self.items.len()).context("Reference intern pool overflow")?;
                self.items.push(value);
                self.table[pos] = id + 1;
                return Ok(id);
            }
            if self.items[(slot - 1) as usize] == value {
                return Ok(slot - 1);
            }
            pos = (pos + 1) & mask;
        }
    }

    fn into_items(self) -> Vec<Vec<u8>> {
        self.items
    }
}

pub(crate) struct LoadedMembers {
    members: Vec<Member>,
    dna_pool: Vec<String>,
    scaffold_pool: Vec<String>,
}

#[derive(Clone, Copy)]
struct Location {
    start: u32,
    end: u32,
    strand: i8,
}

// The maps below are only ever queried, never iterated, so their hasher
// cannot affect any output (see `fxhash`).
struct SampleLocations {
    contigs: FxMap<String, u32>,
    lengths: Vec<usize>,
    annotations: FxMap<String, FxMap<String, Location>>,
}

/// Annotations needed from one sample: scaffold -> annotation IDs.
type NeededAnnotations<'a> = FxMap<&'a str, FxSet<&'a str>>;

struct Selected {
    choice: Choice,
    excluded_refound_short: usize,
    distinct: usize,
    intact: usize,
    exact_samples: usize,
    sources: Vec<String>,
}

/// Replace centroid-only references, without modifying the graph or its members.
pub fn generate_pan_genome_reference(
    graph: &Graph<GeneNode, GeneEdge>,
    gene_data_file: &str,
    input_files: &[String],
    family_names: &HashMap<NodeIndex, String>,
    output_dir: &str,
) -> Result<()> {
    let preload = preload_reference(graph, gene_data_file, input_files.len());
    generate_pan_genome_reference_with(preload, graph, input_files, family_names, output_dir, false)
}

/// The first family-structure problem found while indexing members, in the
/// original loop order (formatted later, as some messages need the name).
enum StructureError {
    TooManyFamilies(std::num::TryFromIntError),
    NoMembers,
    TooManyMembers(std::num::TryFromIntError),
    Duplicate(String),
}

/// The part of reference generation that does not need family names:
/// the member index of every final family and the member metadata read
/// from gene_data.csv. It can run while the presence/absence output (which
/// produces the names) is generated; `generate_pan_genome_reference_with`
/// then reports any error in exactly the original order.
pub struct ReferencePreload<'g> {
    nodes: Vec<NodeIndex>,
    /// Node position and kind of the first structural error, if any; the
    /// families map and members are only complete without one.
    structure_error: Option<(usize, StructureError)>,
    members: Option<Result<LoadedMembers>>,
    _graph: std::marker::PhantomData<&'g ()>,
}

pub fn preload_reference<'g>(
    graph: &'g Graph<GeneNode, GeneEdge>,
    gene_data_file: &str,
    sample_count: usize,
) -> ReferencePreload<'g> {
    let nodes: Vec<_> = graph.node_indices().collect();
    // Sequence ID -> (family, slot). Slots let `read_members` track which IDs
    // it has seen without a second string set.
    let total_members: usize = nodes.iter().map(|&n| graph[n].seq_ids.len()).sum();
    let mut families = FxMap::with_capacity_and_hasher(total_members, Default::default());
    let mut structure_error = None;
    'nodes: for (position, &node) in nodes.iter().enumerate() {
        let cluster = match u32::try_from(position) {
            Ok(cluster) => cluster,
            Err(error) => {
                structure_error = Some((position, StructureError::TooManyFamilies(error)));
                break;
            }
        };
        if graph[node].seq_ids.is_empty() {
            structure_error = Some((position, StructureError::NoMembers));
            break;
        }
        for id in &graph[node].seq_ids {
            let slot = match u32::try_from(families.len()) {
                Ok(slot) => slot,
                Err(error) => {
                    structure_error = Some((position, StructureError::TooManyMembers(error)));
                    break 'nodes;
                }
            };
            if families.insert(id.as_str(), (cluster, slot)).is_some() {
                structure_error = Some((position, StructureError::Duplicate(id.clone())));
                break 'nodes;
            }
        }
    }
    let members = structure_error
        .is_none()
        .then(|| read_members(gene_data_file, &families, sample_count));
    ReferencePreload {
        nodes,
        structure_error,
        members,
        _graph: std::marker::PhantomData,
    }
}

/// Finish reference generation from a preload of the same graph.
pub fn generate_pan_genome_reference_with(
    preload: ReferencePreload<'_>,
    graph: &Graph<GeneNode, GeneEdge>,
    input_files: &[String],
    family_names: &HashMap<NodeIndex, String>,
    output_dir: &str,
    write_codes: bool,
) -> Result<()> {
    let ReferencePreload {
        nodes,
        structure_error,
        members,
        ..
    } = preload;
    // Same checks, in the same order, as the original single loop: per node,
    // the name checks come before that node's structural checks.
    let mut names = HashSet::new();
    for (position, &node) in nodes.iter().enumerate() {
        let name = family_names
            .get(&node)
            .context("Missing output family name")?;
        if name.is_empty() || name.chars().any(char::is_whitespace) || !names.insert(name) {
            bail!("Reference FASTA requires a unique, nonempty family identifier: {name:?}");
        }
        if let Some((error_position, error)) = &structure_error {
            if *error_position == position {
                match error {
                    StructureError::TooManyFamilies(error) => {
                        return Err(
                            anyhow::Error::new(*error).context("Too many reference families")
                        )
                    }
                    StructureError::NoMembers => {
                        bail!("Family {name} has no member sequences for reference selection")
                    }
                    StructureError::TooManyMembers(error) => {
                        return Err(anyhow::Error::new(*error).context("Too many reference members"))
                    }
                    StructureError::Duplicate(id) => {
                        bail!("Sequence {id} belongs to more than one final family")
                    }
                }
            }
        }
    }

    let t_ref0 = std::time::Instant::now();
    let LoadedMembers {
        mut members,
        mut dna_pool,
        scaffold_pool,
    } = members.expect("members are read when the structure is valid")?;
    // Rustaroo's physical-locus tests require genomic order, not HashSet order.
    // (Stable sorts, as before; the parallel one gives the same order.)
    members.par_sort_by(|a, b| a.id.cmp(&b.id));
    let t_sort1 = t_ref0.elapsed();
    let t_loc0 = std::time::Instant::now();

    let mut sample_members = vec![Vec::<usize>::new(); input_files.len()];
    for (index, member) in members.iter().enumerate() {
        sample_members[member.sample as usize].push(index);
    }

    // Resolve each sample's GFF locations and immediately drop its annotation
    // maps so peak RAM stays proportional to active threads rather than N.
    let per_sample: Vec<
        Result<(
            Vec<usize>,
            Vec<(u32, u32, Location)>,
            Option<(usize, anyhow::Error)>,
        )>,
    > = input_files
        .par_iter()
        .zip(&sample_members)
        .map(|(path, indices)| {
            let mut needed = NeededAnnotations::default();
            for &index in indices {
                let member = &members[index];
                if !member.refound {
                    let scaffold = scaffold_pool[member.scaffold as usize].as_str();
                    needed
                        .entry(scaffold)
                        .or_default()
                        .insert(&member.annotation);
                }
            }
            let sample = read_locations(path, &needed)?;
            drop(needed);

            let mut resolved = Vec::with_capacity(indices.len());
            let mut first_error: Option<(usize, anyhow::Error)> = None;
            for &index in indices {
                let member = &members[index];
                let scaffold = scaffold_pool[member.scaffold as usize].as_str();
                let coord = (|| -> Result<(u32, Location)> {
                    let contig = *sample.contigs.get(scaffold).with_context(|| {
                        format!("Missing contig {} for member {}", scaffold, member.id)
                    })?;
                    let location = match member.location {
                        Some(location) => location,
                        None => *sample
                            .annotations
                            .get(scaffold)
                            .and_then(|by_id| by_id.get(&*member.annotation))
                            .with_context(|| {
                                format!("Missing GFF location for member {}", member.id)
                            })?,
                    };
                    if location.start == 0
                        || location.end < location.start
                        || location.end as usize > sample.lengths[contig as usize]
                    {
                        bail!("Out-of-range reference evidence for member {}", member.id);
                    }
                    Ok((contig, location))
                })();
                match coord {
                    Ok((contig, location)) => resolved.push((index as u32, contig, location)),
                    Err(err) => {
                        if first_error.is_none() {
                            first_error = Some((index, err));
                        }
                    }
                }
            }
            Ok((sample.lengths, resolved, first_error))
        })
        .collect();
    drop(sample_members);
    drop(scaffold_pool);

    let mut contig_lengths = Vec::with_capacity(input_files.len());
    let mut resolved_coords: Vec<(u32, Location)> = vec![
        (
            0,
            Location {
                start: 0,
                end: 0,
                strand: 0,
            }
        );
        members.len()
    ];
    let mut earliest_error: Option<(usize, anyhow::Error)> = None;
    for sample_res in per_sample {
        let (lengths, resolved, sample_err) = sample_res?;
        contig_lengths.push(lengths);
        if let Some((idx, err)) = sample_err {
            if earliest_error
                .as_ref()
                .map_or(true, |(best, _)| idx < *best)
            {
                earliest_error = Some((idx, err));
            }
        }
        for (index, contig, location) in resolved {
            resolved_coords[index as usize] = (contig, location);
        }
    }
    if let Some((_, err)) = earliest_error {
        return Err(err);
    }

    let t_loc = t_loc0.elapsed();
    let t_calls0 = std::time::Instant::now();
    let mut pools = Pools::default();
    // Remap interned DNA IDs in sorted member.id order so pool IDs match
    // first-appearance interning verbatim without hashing or cloning DNA.
    let mut dna_remap = vec![u32::MAX; dna_pool.len()];
    let mut calls = Vec::with_capacity(members.len());
    for (index, member) in members.into_iter().enumerate() {
        let (contig, location) = resolved_coords[index];
        let slot = &mut dna_remap[member.dna as usize];
        let dna = if *slot != u32::MAX {
            *slot
        } else {
            let id = u32::try_from(pools.dna.len())?;
            pools.dna.push(std::mem::take(&mut dna_pool[member.dna as usize]));
            *slot = id;
            id
        };
        calls.push((
            member.id.into_string(),
            Call {
                sample: member.sample,
                contig,
                start: location.start,
                end: location.end,
                strand: location.strand,
                dna,
                // Filled in below, once every allele is known.
                protein: 0,
                cluster: member.cluster,
                locus: None,
                refound: member.refound,
            },
        ));
    }
    drop(dna_pool);
    drop(dna_remap);
    drop(resolved_coords);
    crate::release_freed_memory();

    let t_calls = t_calls0.elapsed();
    let t_trans0 = std::time::Instant::now();
    let translated: Vec<Vec<u8>> = pools.dna.par_iter().map(|dna| translate(dna)).collect();
    let mut protein_pool = BytesPool::new();
    let mut dna_proteins = Vec::with_capacity(translated.len());
    for protein in translated {
        dna_proteins.push(protein_pool.intern_owned(protein)?);
    }
    pools.protein = protein_pool.into_items();
    for (_, call) in &mut calls {
        call.protein = dna_proteins[call.dna as usize];
    }
    drop(dna_proteins);
    calls.par_sort_by_key(|(_, call)| (call.sample, call.contig, call.start, call.end));
    let (member_ids, calls): (Vec<_>, Vec<_>) = calls.into_iter().unzip();
    let mut groups = FxMap::<u32, Vec<usize>>::default();
    for (index, call) in calls.iter().enumerate() {
        groups.entry(call.cluster).or_default().push(index);
    }
    let t_trans_sort = t_trans0.elapsed();
    let t_others0 = std::time::Instant::now();
    let others = OtherGenes::new(cluster_reps(&groups, &calls, &pools));
    let t_others = t_others0.elapsed();
    let t_loci0 = std::time::Instant::now();
    let loci = membership_loci(&calls, &pools);
    let t_loci = t_loci0.elapsed();
    let t_sel0 = std::time::Instant::now();
    let selected: Vec<_> = (0..nodes.len())
        .into_par_iter()
        .map(|cluster| {
            let cluster = u32::try_from(cluster)?;
            select(
                cluster,
                &groups[&cluster],
                &calls,
                &pools,
                &others,
                &loci,
                &contig_lengths,
                &member_ids,
            )
        })
        .collect::<Result<_>>()?;
    let excluded_refound_short: usize = selected
        .iter()
        .map(|selected| selected.excluded_refound_short)
        .sum();

    let t_sel = t_sel0.elapsed();
    let t_write0 = std::time::Instant::now();
    let mut fasta = BufWriter::new(File::create(
        Path::new(output_dir).join("pan_genome_reference.fa"),
    )?);
    let mut report = BufWriter::new(File::create(
        Path::new(output_dir).join("reference_report.tsv"),
    )?);
    writeln!(report, "gene\treference_bp\tintact\tselection\tsamples_present\tmodal_end_bp\tmodal_end_samples\textension_samples\tsamples_with_exact_reference\tdistinct_alleles\tintact_alleles\tsource_seq_ids")?;
    for (&node, selected) in nodes.iter().zip(&selected) {
        let name = &family_names[&node];
        writeln!(fasta, ">{name}")?;
        for chunk in selected.choice.dna.as_bytes().chunks(60) {
            fasta.write_all(chunk)?;
            writeln!(fasta)?;
        }
        let choice = &selected.choice;
        writeln!(
            report,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            name,
            choice.dna.len(),
            if choice.intact { "yes" } else { "no" },
            choice.selection,
            graph[node].members.len(),
            choice.modal_end_bp,
            choice.modal_end_samples,
            choice.extension_samples,
            selected.exact_samples,
            selected.distinct,
            selected.intact,
            selected.sources.join(";"),
        )?;
    }
    fasta.flush()?;
    report.flush()?;
    if write_codes {
        write_mutation_codes(
            output_dir,
            input_files,
            &nodes,
            family_names,
            &selected,
            &groups,
            &calls,
            &pools,
            &member_ids,
        )?;
    }
    log::info!(
        "Reference breakdown: sort_members {:.3}s, read_gff_locs {:.3}s, build_calls {:.3}s, trans_sort_grp {:.3}s, other_genes {:.3}s, loci {:.3}s, select {:.3}s, write {:.3}s",
        t_sort1.as_secs_f64(),
        t_loc.as_secs_f64(),
        t_calls.as_secs_f64(),
        t_trans_sort.as_secs_f64(),
        t_others.as_secs_f64(),
        t_loci.as_secs_f64(),
        t_sel.as_secs_f64(),
        t_write0.elapsed().as_secs_f64(),
    );
    log::info!(
        "Reference selection: excluded {} distinct short refound candidates",
        excluded_refound_short
    );
    Ok(())
}

fn write_mutation_codes(
    output_dir: &str,
    input_files: &[String],
    nodes: &[NodeIndex],
    family_names: &HashMap<NodeIndex, String>,
    selected: &[Selected],
    groups: &FxMap<u32, Vec<usize>>,
    calls: &[model::Call],
    pools: &model::Pools,
    member_ids: &[String],
) -> Result<()> {
    let samples: Vec<String> = input_files
        .iter()
        .enumerate()
        .map(|(index, path)| {
            Path::new(path)
                .file_stem()
                .and_then(|stem| stem.to_str())
                .map(str::to_string)
                .unwrap_or_else(|| format!("isolate_{index}"))
        })
        .collect();
    let mut file = BufWriter::new(File::create(
        Path::new(output_dir).join("mutation_codes.tsv"),
    )?);
    writeln!(file, "{}", crate::mutcode::HEADER)?;
    for (cluster, (&node, chosen)) in nodes.iter().zip(selected).enumerate() {
        let cluster = u32::try_from(cluster)?;
        let reference = chosen.choice.dna.as_str();
        let sources: HashSet<&str> = chosen.sources.iter().map(String::as_str).collect();
        let mut copies: Vec<crate::mutcode::Copy<'_>> = groups[&cluster]
            .iter()
            .map(|&index| {
                let id = member_ids[index].as_str();
                let dna = pools.dna[calls[index].dna as usize].as_str();
                crate::mutcode::Copy {
                    sample: &samples[calls[index].sample as usize],
                    id,
                    dna,
                    refound: calls[index].refound,
                    is_reference: dna == reference && sources.contains(id),
                }
            })
            .collect();
        copies.sort_by(|left, right| (left.sample, left.id).cmp(&(right.sample, right.id)));
        crate::mutcode::write_family(&mut file, &family_names[&node], reference, &copies)?;
    }
    file.flush()?;
    Ok(())
}

fn select(
    cluster: u32,
    indexes: &[usize],
    calls: &[Call],
    pools: &Pools,
    others: &OtherGenes,
    locus_ids: &[u32],
    contig_lengths: &[Vec<usize>],
    member_ids: &[String],
) -> Result<Selected> {
    let alleles = alleles_of(indexes, calls, pools, contig_lengths, locus_ids);
    let joined = joined_allele(indexes, calls, pools, locus_ids);
    let mut with_join = alleles.clone();
    let annotated: FxSet<_> = indexes
        .iter()
        .filter_map(|&index| (!calls[index].refound).then_some(calls[index].dna))
        .collect();
    let longest_annotated = annotated
        .iter()
        .map(|&dna| &pools.dna[dna as usize])
        .filter(|dna| is_intact(dna))
        .map(String::len)
        .max()
        .unwrap_or(0);
    let mut excluded_refound_short = 0;
    if longest_annotated > 0 {
        let annotated_sequences: FxSet<_> = annotated
            .iter()
            .map(|&dna| pools.dna[dna as usize].as_str())
            .collect();
        with_join.retain(|allele| {
            let keep = annotated_sequences.contains(allele.dna.as_str())
                || allele.dna.len() * 100 >= longest_annotated * 95;
            if !keep {
                excluded_refound_short += 1;
                log::debug!(
                    "reference_candidate\texcluded_refound_short\tcluster\t{cluster}\tbp\t{}",
                    allele.dna.len()
                );
            }
            keep
        });
    }
    if let Some(dna) = joined {
        let longer = alleles.iter().all(|allele| dna.len() > allele.dna.len());
        if longer {
            with_join.push(Allele {
                dna,
                count: 0,
                synthetic: true,
                finished: 0,
            });
        }
    }
    let choice = choose_reference(&with_join, others, cluster, contig_lengths.len())
        .with_context(|| format!("No reference candidate for final family {cluster}"))?;
    let choice_dna_id = indexes
        .iter()
        .map(|&index| calls[index].dna)
        .find(|&dna_id| pools.dna[dna_id as usize] == choice.dna);
    let mut exact_samples_vec: Vec<u32> = Vec::new();
    let mut sources: Vec<String> = Vec::new();
    if let Some(target_dna) = choice_dna_id {
        for &index in indexes {
            if calls[index].dna == target_dna {
                exact_samples_vec.push(calls[index].sample);
                sources.push(member_ids[index].clone());
            }
        }
        exact_samples_vec.sort_unstable();
        exact_samples_vec.dedup();
    }
    let exact_samples = exact_samples_vec;
    if choice.selection == "joined_fragments" {
        for (dna, parts) in joined_models(indexes, calls, pools, locus_ids) {
            if dna == choice.dna {
                sources.extend(parts.into_iter().map(|index| member_ids[index].clone()));
            }
        }
    }
    sources.sort();
    Ok(Selected {
        excluded_refound_short,
        distinct: alleles.len(),
        intact: alleles
            .iter()
            .filter(|allele| is_intact(&allele.dna))
            .count(),
        exact_samples: exact_samples.len(),
        choice,
        sources,
    })
}

/// The first error in one chunk of gene_data.csv, in line order.
enum MemberError {
    /// Reported as is (I/O, UTF-8, or a field error found after the
    /// member's duplicate check, whose slot and ID are kept so the
    /// duplicate check can still come first).
    Plain(anyhow::Error, Option<(u32, String)>),
    /// "Invalid reference metadata" at this chunk-local line.
    InvalidAt(usize),
}

struct MemberChunk {
    members: Vec<(u32, Member)>,
    dna_pool: Vec<String>,
    scaffold_pool: Vec<String>,
    lines: usize,
    error: Option<MemberError>,
}

/// Parse one line range of gene_data.csv exactly as the serial loop did,
/// except for the duplicate check, which needs every earlier line and is
/// done when the chunks are merged in order.
fn read_member_chunk(
    path: &str,
    (start, end): (u64, u64),
    families: &FxMap<&str, (u32, u32)>,
    sample_count: usize,
) -> MemberChunk {
    let mut chunk = MemberChunk {
        members: Vec::new(),
        dna_pool: Vec::new(),
        scaffold_pool: Vec::new(),
        lines: 0,
        error: None,
    };
    let mut dna_pool = StrPool::new();
    let mut scaffold_pool = StrPool::new();
    let mut upper_buf = Vec::<u8>::new();
    let mut lines = match LineReader::open_range(path, start, end) {
        Ok(lines) => lines,
        Err(error) => {
            chunk.error = Some(MemberError::Plain(error.into(), None));
            return chunk;
        }
    };
    while let Some(line) = lines.next_line() {
        let line = match line {
            Ok(line) => line,
            Err(error) => {
                chunk.error = Some(MemberError::Plain(error.into(), None));
                break;
            }
        };
        let mut fields = [""; 8];
        let mut count = 0;
        for field in line.splitn(8, ',') {
            fields[count] = field;
            count += 1;
        }
        let current_line = chunk.lines;
        chunk.lines += 1;
        if count < 3 {
            continue;
        }
        let Some(&(cluster, slot)) = families.get(fields[2]) else {
            continue;
        };
        if count != 8 {
            chunk.error = Some(MemberError::InvalidAt(current_line));
            break;
        }
        let id = fields[2];
        match parse_member(
            &fields,
            cluster,
            sample_count,
            &mut upper_buf,
            &mut dna_pool,
            &mut scaffold_pool,
        ) {
            Ok(member) => chunk.members.push((slot, member)),
            Err(error) => {
                chunk.error = Some(MemberError::Plain(error, Some((slot, id.to_string()))));
                break;
            }
        }
    }
    chunk.dna_pool = dna_pool.into_items();
    chunk.scaffold_pool = scaffold_pool.into_items();
    chunk
}

/// The checks and fields after the duplicate-ID check, in the original order.
fn parse_member(
    fields: &[&str; 8],
    cluster: u32,
    sample_count: usize,
    upper_buf: &mut Vec<u8>,
    dna_pool: &mut StrPool,
    scaffold_pool: &mut StrPool,
) -> Result<Member> {
    let id = fields[2];
    let sample: usize = id
        .split('_')
        .next()
        .context("Missing member genome ID")?
        .parse()
        .with_context(|| format!("Invalid genome ID in {id}"))?;
    if sample >= sample_count {
        bail!("Genome ID out of range in reference member {id}");
    }
    let sample = u32::try_from(sample)?;
    uppercase_dna_into_bytes(fields[5], upper_buf);
    if upper_buf.is_empty() {
        bail!("Empty reference member sequence {id}");
    }
    let upper_dna = std::str::from_utf8(upper_buf).expect("table output is ASCII");
    let refound = id.contains("refound");
    let location = if refound {
        Some(refound_location(fields[7], id)?)
    } else {
        None
    };
    let dna = dna_pool.intern_str(upper_dna)?;
    let scaffold = scaffold_pool.intern_str(fields[1])?;
    Ok(Member {
        id: Box::<str>::from(id),
        sample,
        cluster,
        scaffold,
        annotation: if refound {
            Box::<str>::default()
        } else {
            Box::<str>::from(fields[3])
        },
        dna,
        refound,
        location,
    })
}

/// Members of the final families, in gene_data.csv order. The file is
/// parsed in parallel line ranges; merging them in order replays the serial
/// loop, so results and the first error are the same.
fn read_members(
    path: &str,
    families: &FxMap<&str, (u32, u32)>,
    sample_count: usize,
) -> Result<LoadedMembers> {
    let mut members = Vec::with_capacity(families.len());
    let mut dna_pool = StrPool::new();
    let mut scaffold_pool = StrPool::new();
    let mut seen = vec![false; families.len()];
    let mut seen_count = 0usize;
    let mut lines = LineReader::open(path)?;
    let header = lines.next_line().context("Empty reference metadata")??;
    if !header.starts_with(
        "gff_file,scaffold_name,clustering_id,annotation_id,prot_sequence,dna_sequence,",
    ) {
        bail!("Reference selection requires the eight-column gene_data.csv schema");
    }
    let body_start = lines.position();
    drop(lines);
    let ranges = crate::line_reader::line_chunks(path, body_start, rayon::current_num_threads())?;
    let chunks: Vec<_> = ranges
        .into_par_iter()
        .map(|range| read_member_chunk(path, range, families, sample_count))
        .collect();
    let mut line_offset = 0usize;
    for chunk in chunks {
        let mut dna_remap = Vec::with_capacity(chunk.dna_pool.len());
        for seq in chunk.dna_pool {
            dna_remap.push(dna_pool.intern_owned(seq)?);
        }
        let mut scaffold_remap = Vec::with_capacity(chunk.scaffold_pool.len());
        for scaffold in chunk.scaffold_pool {
            scaffold_remap.push(scaffold_pool.intern_owned(scaffold)?);
        }
        for (slot, mut member) in chunk.members {
            if std::mem::replace(&mut seen[slot as usize], true) {
                bail!("Duplicate reference member ID {}", member.id);
            }
            seen_count += 1;
            member.dna = dna_remap[member.dna as usize];
            member.scaffold = scaffold_remap[member.scaffold as usize];
            members.push(member);
        }
        match chunk.error {
            None => {}
            Some(MemberError::InvalidAt(line)) => {
                bail!(
                    "Invalid reference metadata at {}:{}",
                    path,
                    line_offset + line + 2
                );
            }
            Some(MemberError::Plain(error, member)) => {
                if let Some((slot, id)) = member {
                    if seen[slot as usize] {
                        bail!("Duplicate reference member ID {id}");
                    }
                }
                return Err(error);
            }
        }
        line_offset += chunk.lines;
    }
    if seen_count != families.len() {
        if let Some(missing) = families
            .iter()
            .find_map(|(id, &(_, slot))| (!seen[slot as usize]).then_some(*id))
        {
            bail!("Missing metadata for reference member {missing}");
        }
    }
    Ok(LoadedMembers {
        members,
        dna_pool: dna_pool.into_items(),
        scaffold_pool: scaffold_pool.into_items(),
    })
}

fn refound_location(description: &str, id: &str) -> Result<Location> {
    let (coordinates, strand) = description
        .strip_prefix("location:")
        .and_then(|text| text.split_once(";strand:"))
        .with_context(|| format!("Missing refound coordinates for {id}"))?;
    let (start, end) = coordinates
        .split_once(':')
        .or_else(|| coordinates.split_once('-'))
        .with_context(|| format!("Invalid refound coordinates for {id}"))?;
    let start: u32 = start
        .parse()
        .with_context(|| format!("Invalid refound start for {id}"))?;
    let end: u32 = end
        .parse()
        .with_context(|| format!("Invalid refound end for {id}"))?;
    let strand = match strand {
        "+" => 1,
        "-" => -1,
        _ => bail!("Invalid refound strand for {id}"),
    };
    // Rustaroo stores refound locations as zero-based, half-open intervals.
    Ok(Location {
        start: start
            .checked_add(1)
            .context("Refound coordinate overflow")?,
        end,
        strand,
    })
}

fn read_locations(path: &str, needed: &NeededAnnotations<'_>) -> Result<SampleLocations> {
    let raw = std::fs::read(path).with_context(|| format!("Failed to open {path}"))?;
    let mut contigs = FxMap::default();
    let mut lengths = Vec::<usize>::new();
    let mut annotations: FxMap<String, FxMap<String, Location>> = FxMap::default();
    let mut needed_rows = String::new();

    // Locate the ##FASTA section boundary line.
    let mut fasta_start = None;
    let mut gff_end = raw.len();
    let mut pos = 0usize;
    let finder = memchr::memmem::Finder::new(b"##FASTA");
    while let Some(rel) = finder.find(&raw[pos..]) {
        let hit = pos + rel;
        let line_start = memchr::memrchr(b'\n', &raw[..hit]).map_or(0, |p| p + 1);
        let line_end = memchr::memchr(b'\n', &raw[hit..]).map_or(raw.len(), |r| hit + r);
        let trimmed = raw[line_start..line_end].trim_ascii();
        if trimmed == b"##FASTA" {
            if fasta_start.is_some() {
                bail!("Multiple FASTA sections in reference input {path}");
            }
            gff_end = line_start;
            fasta_start = Some(if line_end < raw.len() { line_end + 1 } else { raw.len() });
        }
        pos = if line_end < raw.len() { line_end + 1 } else { raw.len() };
    }
    let fasta_start = fasta_start.with_context(|| format!("Missing FASTA section in reference input {path}"))?;

    // Scan GFF lines (before ##FASTA) directly in bytes.
    let gff = &raw[..gff_end];
    let mut gpos = 0usize;
    while gpos < gff.len() {
        let nl = memchr::memchr(b'\n', &gff[gpos..]).map_or(gff.len(), |r| gpos + r);
        let line_bytes = gff[gpos..nl].trim_ascii();
        gpos = if nl < gff.len() { nl + 1 } else { gff.len() };
        if line_bytes.is_empty() || line_bytes[0] == b'#' {
            continue;
        }
        let line_str = std::str::from_utf8(line_bytes)
            .with_context(|| format!("Invalid UTF-8 in GFF {path}"))?;
        let line: std::borrow::Cow<str> = if memchr::memchr(b',', line_bytes).is_some() {
            line_str.replace(',', "").into()
        } else {
            line_str.into()
        };
        let mut fields = [""; 9];
        let mut count = 0;
        for field in line.split('\t').take(9) {
            fields[count] = field;
            count += 1;
        }
        if count < 9 || fields[2] != "CDS" {
            continue;
        }
        let Some(id) = fields[8]
            .split(';')
            .find_map(|attr| attr.trim().strip_prefix("ID="))
        else {
            continue;
        };
        if !needed
            .get(fields[0])
            .is_some_and(|annotations| annotations.contains(id))
        {
            continue;
        }
        needed_rows.push_str(&line);
        needed_rows.push('\n');
    }

    // Count FASTA contig lengths directly from bytes without per-line UTF-8/String overhead.
    let fb = &raw[fasta_start..];
    let mut fpos = 0usize;
    let mut current: Option<usize> = None;
    while fpos < fb.len() {
        let nl = memchr::memchr(b'\n', &fb[fpos..]).map_or(fb.len(), |r| fpos + r);
        let mut line = &fb[fpos..nl];
        if line.last() == Some(&b'\r') {
            line = &line[..line.len() - 1];
        }
        if line.first().is_some_and(|b| b.is_ascii_whitespace())
            || line.last().is_some_and(|b| b.is_ascii_whitespace())
        {
            line = line.trim_ascii();
        }
        fpos = if nl < fb.len() { nl + 1 } else { fb.len() };
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            let hdr = std::str::from_utf8(&line[1..])
                .with_context(|| format!("Invalid UTF-8 in FASTA header of {path}"))?;
            let id = hdr
                .split_whitespace()
                .next()
                .context("Empty reference contig name")?;
            if contigs.contains_key(id) {
                bail!("Duplicate reference contig {id} in {path}");
            }
            let index = u32::try_from(lengths.len())?;
            contigs.insert(id.to_string(), index);
            lengths.push(0);
            current = Some(index as usize);
        } else {
            let index =
                current.with_context(|| format!("Sequence without a FASTA header in {path}"))?;
            lengths[index] = lengths[index]
                .checked_add(line.len())
                .context("Contig length overflow")?;
        }
    }

    for cds in gff_cds(&needed_rows, false)
        .with_context(|| format!("Reading reference annotations in {path}"))?
    {
        let id = cds.id.context("Missing reference annotation ID")?;
        let by_id = match annotations.get_mut(cds.seqid) {
            Some(by_id) => by_id,
            None => annotations.entry(cds.seqid.to_string()).or_default(),
        };
        by_id.insert(
            id.to_string(),
            Location {
                start: u32::try_from(cds.start)?,
                end: u32::try_from(cds.end)?,
                strand: if cds.strand == "-" { -1 } else { 1 },
            },
        );
    }
    Ok(SampleLocations {
        contigs,
        lengths,
        annotations,
    })
}
