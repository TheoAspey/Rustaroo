//! Generate output files - presence/absence matrices, GML, alignments
//!
//! Port of core output generation from rustaroo/generate_output.py

use crate::network::ordered_edges;
use crate::network::Graph;
use crate::network::{GeneEdge, GeneNode};
use anyhow::{Context, Result};
use petgraph::graph::NodeIndex;
use petgraph::visit::{IntoEdgeReferences, IntoNodeIdentifiers};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

pub use crate::reference::{
    generate_pan_genome_reference, generate_pan_genome_reference_with, preload_reference,
};

/// Read-only clustering-ID to annotation-ID lookup for output generation.
pub trait StringLookup {
    fn get_str(&self, key: &str) -> Option<&str>;
}

impl<S: std::hash::BuildHasher> StringLookup for HashMap<String, String, S> {
    fn get_str(&self, key: &str) -> Option<&str> {
        self.get(key).map(String::as_str)
    }
}

impl StringLookup for crate::find_missing::AnnotationIds {
    fn get_str(&self, key: &str) -> Option<&str> {
        self.get(key)
    }
}

/// Generate Roary-style gene presence/absence CSV
pub fn generate_roary_gene_presence_absence<M: StringLookup>(
    graph: &Graph<GeneNode, GeneEdge>,
    mems_to_isolates: &HashMap<usize, String>,
    orig_ids: &M,
    output_dir: &str,
) -> Result<HashMap<NodeIndex, String>> {
    let mut members: Vec<_> = mems_to_isolates.iter().collect();
    members.sort_by_key(|(member, _)| **member);
    let isolates: Vec<&str> = members.iter().map(|(_, name)| name.as_str()).collect();
    let mems_to_index: HashMap<usize, usize> = members
        .into_iter()
        .enumerate()
        .map(|(i, (mem, _))| (*mem, i))
        .collect();

    // Create output files
    let roary_path = Path::new(output_dir).join("gene_presence_absence_roary.csv");
    let csv_path = Path::new(output_dir).join("gene_presence_absence.csv");
    let rtab_path = Path::new(output_dir).join("gene_presence_absence.Rtab");

    let mut roary_file = BufWriter::with_capacity(256 * 1024, File::create(roary_path)?);
    let mut csv_file = BufWriter::with_capacity(256 * 1024, File::create(csv_path)?);
    let mut rtab_file = BufWriter::with_capacity(256 * 1024, File::create(rtab_path)?);

    // Write headers
    roary_file.write_all(
        b"Gene,Non-unique Gene name,Annotation,No. isolates,No. sequences,\
          Avg sequences per isolate,Genome Fragment,Order within Fragment,\
          Accessory Fragment,Accessory Order with Fragment,QC,\
          Min group size nuc,Max group size nuc,Avg group size nuc",
    )?;
    for name in &isolates {
        roary_file.write_all(b",")?;
        roary_file.write_all(name.as_bytes())?;
    }
    roary_file.write_all(b"\n")?;

    csv_file.write_all(b"Gene,Non-unique Gene name,Annotation")?;
    for name in &isolates {
        csv_file.write_all(b",")?;
        csv_file.write_all(name.as_bytes())?;
    }
    csv_file.write_all(b"\n")?;

    rtab_file.write_all(b"Gene")?;
    for name in &isolates {
        rtab_file.write_all(b"\t")?;
        rtab_file.write_all(name.as_bytes())?;
    }
    rtab_file.write_all(b"\n")?;

    // Pass 1: assign deterministic family names and fragment indices in graph
    // node order and compute each row's exact non-empty isolate count without
    // buffering the full presence/absence matrix in memory.
    let mut used_gene_names = HashSet::new();
    used_gene_names.insert("".to_string());
    let mut unique_id_count = 0usize;
    let mut frag = 0usize;
    let mut family_names = HashMap::with_capacity(graph.node_count());
    let mut order: Vec<(usize, usize, NodeIndex)> = Vec::with_capacity(graph.node_count());
    let mut seen_stamp = vec![0u32; isolates.len()];
    let mut stamp = 0u32;
    let mut seq_ids: Vec<&str> = Vec::new();

    for node_idx in graph.node_identifiers() {
        frag += 1;
        let node = &graph[node_idx];

        let name = node
            .annotation
            .trim()
            .trim_matches(';')
            .split(';')
            .filter(|s| !s.is_empty())
            .collect::<Vec<_>>()
            .join("~~~");

        let clean_name: String = name
            .chars()
            .filter(|c| c.is_alphanumeric() || *c == '_' || *c == '~')
            .collect();

        let lower = clean_name.to_lowercase();
        let gene_name = if !used_gene_names.contains(&lower) {
            used_gene_names.insert(lower);
            clean_name
        } else {
            let fallback = format!("group_{}", unique_id_count);
            unique_id_count += 1;
            fallback
        };
        family_names.insert(node_idx, gene_name);

        if stamp == u32::MAX {
            seen_stamp.fill(0);
            stamp = 1;
        } else {
            stamp += 1;
        }

        seq_ids.clear();
        seq_ids.extend(node.seq_ids.iter().map(String::as_str));
        seq_ids.sort_unstable();

        let mut entry_size = 0usize;
        for &seq_id in &seq_ids {
            let (member, _) = seq_id.split_once('_').with_context(|| {
                format!(
                    "Invalid clustering ID in presence/absence output: {}",
                    seq_id
                )
            })?;
            let member: usize = member
                .parse()
                .with_context(|| format!("Invalid genome ID in sequence {}", seq_id))?;
            let idx = *mems_to_index
                .get(&member)
                .with_context(|| format!("Missing isolate name for genome {}", member))?;
            let id = orig_ids.get_str(seq_id).unwrap_or(seq_id);
            if !id.is_empty() && seen_stamp[idx] != stamp {
                seen_stamp[idx] = stamp;
                entry_size += 1;
            }
        }

        order.push((entry_size, frag, node_idx));
    }
    drop(seen_stamp);

    // Stable descending sort by isolate count preserves node order on ties.
    order.sort_by(|a, b| b.0.cmp(&a.0));

    // Pass 2: stream one family row at a time using a single reusable row buffer.
    let mut pres_abs = vec![String::new(); isolates.len()];
    let mut touched = Vec::with_capacity(isolates.len());
    let mut csv_cells = Vec::new();
    let mut binary_cells = b"\t0".repeat(isolates.len());
    if isolates.is_empty() {
        binary_cells.push(b'\t');
    }
    binary_cells.push(b'\n');

    for (_size, frag, node_idx) in order {
        let node = &graph[node_idx];
        let gene_name = &family_names[&node_idx];

        seq_ids.clear();
        seq_ids.extend(node.seq_ids.iter().map(String::as_str));
        seq_ids.sort_unstable();

        for &seq_id in &seq_ids {
            let (member, _) = seq_id
                .split_once('_')
                .expect("clustering ID validated in pass 1");
            let member: usize = member.parse().expect("genome ID validated in pass 1");
            let idx = mems_to_index[&member];
            let id = orig_ids.get_str(seq_id).unwrap_or(seq_id);
            let slot = &mut pres_abs[idx];
            if slot.is_empty() {
                if !id.is_empty() {
                    touched.push(idx);
                    slot.push_str(id);
                }
            } else {
                slot.push(';');
                slot.push_str(id);
            }
        }

        let avg_seqs = node.seq_ids.len() as f64 / node.size.max(1) as f64;
        let min_len = *node.lengths.iter().min().unwrap_or(&0);
        let max_len = *node.lengths.iter().max().unwrap_or(&0);
        let avg_len = if !node.lengths.is_empty() {
            node.lengths.iter().sum::<usize>() as f64 / node.lengths.len() as f64
        } else {
            0.0
        };

        write!(
            roary_file,
            "{},{},{},{},{},{:.2},{},1,,,,{},{},{:.1}",
            gene_name,
            node.annotation,
            node.description,
            node.size,
            node.seq_ids.len(),
            avg_seqs,
            frag,
            min_len,
            max_len,
            avg_len,
        )?;
        csv_cells.clear();
        for cell in &pres_abs {
            csv_cells.push(b',');
            csv_cells.extend_from_slice(cell.as_bytes());
        }
        csv_cells.push(b'\n');
        roary_file.write_all(&csv_cells)?;

        write!(
            csv_file,
            "{},{},{}",
            gene_name, node.annotation, node.description
        )?;
        csv_file.write_all(&csv_cells)?;

        rtab_file.write_all(gene_name.as_bytes())?;
        for &idx in &touched {
            binary_cells[2 * idx + 1] = b'1';
        }
        rtab_file.write_all(&binary_cells)?;
        for idx in touched.drain(..) {
            binary_cells[2 * idx + 1] = b'0';
            pres_abs[idx].clear();
        }
    }

    roary_file.flush()?;
    csv_file.flush()?;
    rtab_file.flush()?;
    Ok(family_names)
}

/// Presence/absence of local rearrangements, as Panaroo's
/// `struct_presence_absence.Rtab`.
///
/// A row is a gene with at least three neighbours and one pair of those
/// edges. The genomes in the row are the genomes that use both edges, and
/// the row is kept when that set is at least `min_variant_support`. The name
/// is `neighbour-centre-neighbour`, in the order the edges were added.
pub fn generate_common_struct_presence_absence(
    graph: &Graph<GeneNode, GeneEdge>,
    family_names: &HashMap<NodeIndex, String>,
    mems_to_isolates: &HashMap<usize, String>,
    output_dir: &str,
    min_variant_support: usize,
) -> Result<()> {
    let mut isolates: Vec<_> = mems_to_isolates.iter().collect();
    isolates.sort_by_key(|(member, _)| **member);
    let members: Vec<usize> = isolates.iter().map(|(member, _)| **member).collect();
    let isolate_names: Vec<&str> = isolates.iter().map(|(_, name)| name.as_str()).collect();

    // Walk centres from oldest to newest so a rebuilt graph keeps the same
    // row order. Edge pairs follow the order the edges were inserted.
    let mut centres: Vec<NodeIndex> = graph.node_identifiers().collect();
    centres.sort_by_key(|node| (graph[*node].creation_order, node.index()));

    let path = Path::new(output_dir).join("struct_presence_absence.Rtab");
    let mut file = BufWriter::new(File::create(path)?);
    file.write_all(b"Gene")?;
    for name in isolate_names {
        write!(file, "\t{name}")?;
    }
    file.write_all(b"\n")?;

    let mut incident = Vec::new();
    let mut shared = Vec::new();
    for centre in centres {
        ordered_edges(graph, centre, &mut incident);
        if incident.len() < 3 {
            continue;
        }
        let centre_name = family_names.get(&centre).map_or("", String::as_str);
        for left in 0..incident.len() {
            let left_edge = incident[left].1;
            let first_name = family_names.get(&incident[left].2).map_or("", String::as_str);
            for right in (left + 1)..incident.len() {
                let right_edge = incident[right].1;
                shared.clear();
                shared.extend(
                    graph[left_edge]
                        .members
                        .intersection(&graph[right_edge].members)
                        .copied(),
                );
                if shared.len() < min_variant_support {
                    continue;
                }
                let second_name = family_names
                    .get(&incident[right].2)
                    .map_or("", String::as_str);
                write!(file, "{first_name}-{centre_name}-{second_name}")?;
                // Both `members` and `shared` (from BTreeSet intersection) are
                // strictly ascending, so a single linear merge matches `contains`.
                let mut si = 0;
                for &member in &members {
                    while si < shared.len() && shared[si] < member {
                        si += 1;
                    }
                    if si < shared.len() && shared[si] == member {
                        file.write_all(b"\t1")?;
                        si += 1;
                    } else {
                        file.write_all(b"\t0")?;
                    }
                }
                file.write_all(b"\n")?;
            }
        }
    }
    file.flush()?;
    Ok(())
}

/// Write GML that Panaroo's graph merger can load.
///
/// `isolateNames` is a NetworkX list, including when there is one genome:
/// Panaroo flattens that attribute with `chain.from_iterable`, which walks
/// the characters of a bare string. Centroids, DNA, and protein are one
/// semicolon-joined string each, because the merger calls `.split(";")`
/// on them. Members, sequence IDs, and lengths stay lists.
pub fn write_gml(
    graph: &Graph<GeneNode, GeneEdge>,
    isolate_names: &[impl AsRef<str>],
    output_path: &str,
) -> Result<()> {
    let mut file = BufWriter::new(File::create(output_path)?);

    writeln!(file, "graph [")?;
    writeln!(file, "  directed 0")?;
    write_gml_string_list(&mut file, "  ", "isolateNames", isolate_names)?;

    // Write nodes
    for node_idx in graph.node_identifiers() {
        let node = &graph[node_idx];
        writeln!(file, "  node [")?;
        writeln!(file, "    id {}", node_idx.index())?;
        writeln!(file, "    label \"{}\"", node_idx.index())?;
        writeln!(file, "    size {}", node.size)?;
        writeln!(file, "    maxLenId {}", node.max_len_id)?;
        writeln!(file, "    hasEnd {}", if node.has_end { 1 } else { 0 })?;
        writeln!(file, "    paralog {}", if node.paralog { 1 } else { 0 })?;
        writeln!(
            file,
            "    mergedDNA {}",
            if node.merged_dna { 1 } else { 0 }
        )?;
        write_gml_joined(&mut file, "centroid", &node.centroid)?;
        write_gml_list(
            &mut file,
            "members",
            &node.members.iter().collect::<Vec<_>>(),
            false,
        )?;
        let mut seq_ids: Vec<_> = node.seq_ids.iter().collect();
        seq_ids.sort();
        write_gml_list(&mut file, "seqIDs", &seq_ids, true)?;
        write_gml_joined(&mut file, "dna", &node.dna)?;
        write_gml_joined(&mut file, "protein", &node.protein)?;
        write_gml_list(&mut file, "lengths", &node.lengths, false)?;
        writeln!(file, "    longCentroidID {}", node.long_centroid_id.0)?;
        writeln!(
            file,
            "    longCentroidID \"{}\"",
            escape_gml(&node.long_centroid_id.1)
        )?;
        writeln!(file, "    annotation \"{}\"", escape_gml(&node.annotation))?;
        writeln!(
            file,
            "    description \"{}\"",
            escape_gml(&node.description)
        )?;
        writeln!(file, "  ]")?;
    }

    // Write edges
    use petgraph::visit::EdgeRef;
    for edge in graph.edge_references() {
        writeln!(file, "  edge [")?;
        writeln!(file, "    source {}", edge.source().index())?;
        writeln!(file, "    target {}", edge.target().index())?;
        writeln!(file, "    size {}", edge.weight().size)?;
        write_gml_list(
            &mut file,
            "members",
            &edge.weight().members.iter().collect::<Vec<_>>(),
            false,
        )?;
        writeln!(file, "  ]")?;
    }

    writeln!(file, "]")?;
    file.flush()?;
    Ok(())
}

/// Escape special characters for GML format
fn escape_gml(s: &str) -> String {
    let mut escaped = String::new();
    for character in s.chars() {
        if matches!(character, '&' | '"' | '\r' | '\n') || !character.is_ascii() {
            escaped.push_str(&format!("&#{};", character as u32));
        } else {
            escaped.push(character);
        }
    }
    escaped
}

/// One GML string. Panaroo splits this value on `;` after NetworkX reads it.
fn write_gml_joined(file: &mut impl Write, key: &str, values: &[String]) -> Result<()> {
    writeln!(
        file,
        "    {} \"{}\"",
        key,
        escape_gml(&values.join(";"))
    )?;
    Ok(())
}

/// NetworkX list. The start marker keeps a single value a list on read.
fn write_gml_string_list(
    file: &mut impl Write,
    indent: &str,
    key: &str,
    values: &[impl AsRef<str>],
) -> Result<()> {
    writeln!(file, "{indent}{key} \"_networkx_list_start\"")?;
    for value in values {
        writeln!(file, "{indent}{key} \"{}\"", escape_gml(value.as_ref()))?;
    }
    Ok(())
}

fn write_gml_list<T: std::fmt::Display>(
    file: &mut impl Write,
    key: &str,
    values: &[T],
    quoted: bool,
) -> Result<()> {
    match values.len() {
        0 => writeln!(file, "    {} \"[]\"", key)?,
        1 => writeln!(file, "    {} \"_networkx_list_start\"", key)?,
        _ => {}
    }
    for value in values {
        if quoted {
            writeln!(file, "    {} \"{}\"", key, escape_gml(&value.to_string()))?;
        } else {
            writeln!(file, "    {} {}", key, value)?;
        }
    }
    Ok(())
}

/// Generate summary statistics
pub fn write_summary_stats(
    graph: &Graph<GeneNode, GeneEdge>,
    output_dir: &str,
    n_isolates: usize,
) -> Result<()> {
    let stats_path = Path::new(output_dir).join("summary_statistics.txt");
    let mut file = BufWriter::new(File::create(stats_path)?);

    let n_nodes = graph.node_count();
    let n_edges = graph.edge_count();

    let core_genes = graph
        .node_identifiers()
        .filter(|&n| graph[n].size >= n_isolates)
        .count();

    let accessory_genes = n_nodes - core_genes;

    writeln!(file, "Number of isolates: {}", n_isolates)?;
    writeln!(file, "Total gene families: {}", n_nodes)?;
    writeln!(file, "Core gene families (>= 99%): {}", core_genes)?;
    writeln!(file, "Accessory gene families: {}", accessory_genes)?;
    writeln!(file, "Total edges in graph: {}", n_edges)?;
    file.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_escape_gml() {
        assert_eq!(escape_gml("test\"quote"), "test&#34;quote");
        assert_eq!(escape_gml("test\\slash"), "test\\slash");
        assert_eq!(escape_gml("&\n\u{03b1}"), "&#38;&#10;&#945;");
    }

    #[test]
    fn gml_preserves_family_membership_sequences_and_singleton_lists() -> Result<()> {
        let dir = tempfile::TempDir::new()?;
        let path = dir.path().join("graph.gml");
        let mut graph = Graph::default();
        let first = graph.add_node(GeneNode {
            size: 1,
            centroid: vec!["0_0_1".into(), "1_0_2".into()],
            members: std::collections::BTreeSet::from([0]),
            seq_ids: HashSet::from(["0_0_1".into()]),
            dna: vec!["ATGAAA".into(), "ATGCCC".into()],
            protein: vec!["MK".into(), "MP".into()],
            lengths: vec![6],
            long_centroid_id: (6, "0_0_1".into()),
            annotation: "a\"b&c".into(),
            ..Default::default()
        });
        let second = graph.add_node(graph[first].clone());
        graph.add_edge(
            first,
            second,
            GeneEdge {
                size: 1,
                members: std::collections::BTreeSet::from([0]),
                ..GeneEdge::default()
            },
        );
        write_gml(
            &graph,
            &["genome_a".to_string()],
            path.to_str().unwrap(),
        )?;
        let output = std::fs::read_to_string(path)?;
        assert!(output.contains(
            "isolateNames \"_networkx_list_start\"\n  isolateNames \"genome_a\""
        ));
        assert!(output.contains("label \"0\""));
        assert!(output.contains("centroid \"0_0_1;1_0_2\""));
        assert!(!output.contains("centroid \"_networkx_list_start\""));
        assert!(output.contains("members \"_networkx_list_start\"\n    members 0"));
        assert!(output.contains("seqIDs \"_networkx_list_start\"\n    seqIDs \"0_0_1\""));
        assert!(output.contains("dna \"ATGAAA;ATGCCC\""));
        assert!(output.contains("protein \"MK;MP\""));
        assert!(!output.contains("dna \"_networkx_list_start\""));
        assert!(output.contains("annotation \"a&#34;b&#38;c\""));
        Ok(())
    }

    #[test]
    fn presence_absence_preserves_genome_order_and_original_ids() -> Result<()> {
        let dir = tempfile::TempDir::new()?;
        let mut graph = Graph::default();
        graph.add_node(GeneNode {
            annotation: "gene".into(),
            size: 2,
            seq_ids: HashSet::from(["2_0_1".into(), "0_0_2".into(), "0_0_1".into()]),
            ..Default::default()
        });
        let names = HashMap::from([
            (2, "last".into()),
            (0, "first".into()),
            (1, "middle".into()),
        ]);
        let ids = HashMap::from([
            ("0_0_1".into(), "original_a".into()),
            ("0_0_2".into(), "original_b".into()),
            ("2_0_1".into(), "original_c".into()),
        ]);
        generate_roary_gene_presence_absence(&graph, &names, &ids, dir.path().to_str().unwrap())?;
        let csv = std::fs::read_to_string(dir.path().join("gene_presence_absence.csv"))?;
        let lines: Vec<_> = csv.lines().collect();
        assert_eq!(
            lines[0],
            "Gene,Non-unique Gene name,Annotation,first,middle,last"
        );
        assert_eq!(lines[1], "gene,gene,,original_a;original_b,,original_c");
        Ok(())
    }

    #[test]
    fn sparse_rows_preserve_all_output_bytes_and_stable_ties() -> Result<()> {
        let dir = tempfile::TempDir::new()?;
        let mut graph = Graph::default();
        graph.add_node(GeneNode {
            annotation: "gene".into(),
            description: "first".into(),
            size: 1,
            seq_ids: HashSet::from(["0_0_1".into()]),
            lengths: vec![3],
            ..Default::default()
        });
        graph.add_node(GeneNode {
            annotation: "gene".into(),
            description: "second".into(),
            size: 1,
            seq_ids: HashSet::from(["1_0_1".into(), "1_0_2".into()]),
            lengths: vec![3, 6],
            ..Default::default()
        });
        graph.add_node(GeneNode {
            annotation: "other".into(),
            size: 2,
            seq_ids: HashSet::from(["0_0_2".into(), "1_0_3".into()]),
            lengths: vec![6],
            ..Default::default()
        });
        let names = HashMap::from([(0, "A".into()), (1, "B".into())]);
        let ids = HashMap::from([("1_0_1".into(), "".into()), ("1_0_2".into(), "real".into())]);
        generate_roary_gene_presence_absence(&graph, &names, &ids, dir.path().to_str().unwrap())?;
        assert_eq!(std::fs::read_to_string(dir.path().join("gene_presence_absence.csv"))?,
            "Gene,Non-unique Gene name,Annotation,A,B\nother,other,,0_0_2,1_0_3\ngene,gene,first,0_0_1,\ngroup_0,gene,second,,real\n");
        assert_eq!(
            std::fs::read_to_string(dir.path().join("gene_presence_absence.Rtab"))?,
            "Gene\tA\tB\nother\t1\t1\ngene\t1\t0\ngroup_0\t0\t1\n"
        );
        assert_eq!(std::fs::read_to_string(dir.path().join("gene_presence_absence_roary.csv"))?,
            "Gene,Non-unique Gene name,Annotation,No. isolates,No. sequences,Avg sequences per isolate,Genome Fragment,Order within Fragment,Accessory Fragment,Accessory Order with Fragment,QC,Min group size nuc,Max group size nuc,Avg group size nuc,A,B\nother,other,,2,2,1.00,3,1,,,,6,6,6.0,0_0_2,1_0_3\ngene,gene,first,1,1,1.00,1,1,,,,3,3,3.0,0_0_1,\ngroup_0,gene,second,1,2,2.00,2,1,,,,3,6,4.5,,real\n");
        Ok(())
    }

    #[test]
    fn structural_variants_keep_edge_pairs_shared_by_enough_genomes() -> Result<()> {
        use crate::network::add_ordered_edge;

        let dir = tempfile::TempDir::new()?;
        let mut graph = Graph::default();
        let centre = graph.add_node(GeneNode {
            creation_order: 0,
            ..Default::default()
        });
        let left = graph.add_node(GeneNode {
            creation_order: 1,
            ..Default::default()
        });
        let right = graph.add_node(GeneNode {
            creation_order: 2,
            ..Default::default()
        });
        let rare = graph.add_node(GeneNode {
            creation_order: 3,
            ..Default::default()
        });
        let side = graph.add_node(GeneNode {
            creation_order: 4,
            ..Default::default()
        });
        let genomes = |ids: &[usize]| ids.iter().copied().collect();
        add_ordered_edge(
            &mut graph,
            centre,
            left,
            GeneEdge {
                size: 2,
                members: genomes(&[0, 1]),
                ..Default::default()
            },
        );
        add_ordered_edge(
            &mut graph,
            centre,
            right,
            GeneEdge {
                size: 2,
                members: genomes(&[0, 1]),
                ..Default::default()
            },
        );
        add_ordered_edge(
            &mut graph,
            centre,
            rare,
            GeneEdge {
                size: 1,
                members: genomes(&[1]),
                ..Default::default()
            },
        );
        // Two neighbours: a linear gene, so it contributes no rearrangement.
        add_ordered_edge(
            &mut graph,
            left,
            side,
            GeneEdge {
                size: 1,
                members: genomes(&[0]),
                ..Default::default()
            },
        );

        let names = HashMap::from([
            (centre, "centre".into()),
            (left, "left".into()),
            (right, "right".into()),
            (rare, "rare".into()),
            (side, "side".into()),
        ]);
        let isolates = HashMap::from([(0, "g0".into()), (1, "g1".into()), (2, "g2".into())]);
        generate_common_struct_presence_absence(
            &graph,
            &names,
            &isolates,
            dir.path().to_str().unwrap(),
            2,
        )?;
        assert_eq!(
            std::fs::read_to_string(dir.path().join("struct_presence_absence.Rtab"))?,
            "Gene\tg0\tg1\tg2\nleft-centre-right\t1\t1\t0\n"
        );
        Ok(())
    }
}
