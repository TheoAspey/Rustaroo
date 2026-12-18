//! Complete Prokka GFF parsing and sequence extraction
//!

use anyhow::{Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::Write;
use std::path::Path;

/// Gene record extracted from GFF
#[derive(Debug, Clone)]
pub struct GeneRecord {
    pub id: String,
    pub annotation_id: String,
    pub name: String,
    pub description: String,
    pub scaffold: String,
    pub start: usize,
    pub dna_sequence: String,
    pub protein_sequence: String,
}

#[derive(Clone, Copy)]
struct CdsPart<'a> {
    start: usize,
    end: usize,
    phase: &'a str,
}

pub(crate) struct GffCds<'a> {
    pub id: Option<&'a str>,
    pub seqid: &'a str,
    pub start: usize,
    pub end: usize,
    pub strand: &'a str,
    attributes: &'a str,
    first_part: CdsPart<'a>,
    extra_parts: Vec<CdsPart<'a>>,
}

fn attribute<'a>(attributes: &'a str, prefix: &str) -> Option<&'a str> {
    attributes
        .split(';')
        .find_map(|attr| attr.trim().strip_prefix(prefix))
}

// GFF3 permits one discontinuous feature to occupy several rows with the same ID.
pub(crate) fn gff_cds(section: &str, strict_columns: bool) -> Result<Vec<GffCds<'_>>> {
    let est = section.len() / 220;
    let mut features: Vec<GffCds<'_>> = Vec::with_capacity(est);
    let mut by_id: crate::reference::fxhash::HashMap<&str, usize> =
        crate::reference::fxhash::HashMap::with_capacity_and_hasher(est, Default::default());
    let sb = section.as_bytes();
    let mut pos = 0usize;
    while pos < sb.len() {
        let nl = memchr::memchr(b'\n', &sb[pos..]).map_or(sb.len(), |r| pos + r);
        let line = section[pos..nl].trim();
        pos = if nl < sb.len() { nl + 1 } else { sb.len() };
        if line.is_empty() || line.as_bytes()[0] == b'#' {
            continue;
        }
        let mut fields = [""; 9];
        let mut iter = line.split('\t');
        let mut count = 0usize;
        while count < 9 {
            match iter.next() {
                Some(f) => {
                    fields[count] = f;
                    count += 1;
                }
                None => break,
            }
        }
        if strict_columns && (count != 9 || iter.next().is_some()) {
            anyhow::bail!("Invalid GFF annotation");
        }
        if count < 9 || fields[2] != "CDS" {
            continue;
        }
        let start = fields[3].parse().context("Invalid GFF start coordinate")?;
        let end = fields[4].parse().context("Invalid GFF end coordinate")?;
        let id = attribute(fields[8], "ID=");
        if start == 0 || end < start {
            anyhow::bail!(
                "Out-of-range GFF coordinates {}..{} for annotation {}",
                start,
                end,
                id.unwrap_or("")
            );
        }
        let part = CdsPart {
            start,
            end,
            phase: fields[7],
        };
        if let Some(id) = id {
            let index = *by_id.entry(id).or_insert(features.len());
            if let Some(cds) = features.get_mut(index) {
                let dup_coord = (cds.first_part.start, cds.first_part.end) == (start, end)
                    || cds.extra_parts.iter().any(|p| (p.start, p.end) == (start, end));
                if cds.seqid != fields[0]
                    || cds.strand != fields[6]
                    || attribute(cds.attributes, "Parent=") != attribute(fields[8], "Parent=")
                    || dup_coord
                {
                    anyhow::bail!(
                        "Duplicate GFF annotation ID {} with conflicting CDS rows",
                        id
                    );
                }
                cds.start = cds.start.min(start);
                cds.end = cds.end.max(end);
                cds.extra_parts.push(part);
                continue;
            }
        }
        features.push(GffCds {
            id,
            seqid: fields[0],
            start,
            end,
            strand: fields[6],
            attributes: fields[8],
            first_part: part,
            extra_parts: Vec::new(),
        });
    }
    for cds in &mut features {
        if !cds.extra_parts.is_empty() {
            cds.extra_parts.push(cds.first_part);
            cds.extra_parts.sort_unstable_by_key(|part| part.start);
            if cds.strand == "-" {
                cds.extra_parts.reverse();
            }
            cds.first_part = cds.extra_parts.remove(0);
        }
    }
    Ok(features)
}

/// Translate DNA to protein using bacterial codon table
pub fn translate(dna: &str, table: usize) -> String {
    // ASCII input (all real DNA) takes a byte-level path with exactly the same
    // result; anything else uses the original Unicode-aware implementation.
    if !dna.is_ascii() {
        return translate_str(dna, table);
    }
    let dna = dna.as_bytes();
    let mut protein = Vec::with_capacity(dna.len() / 3);
    for codon in dna.chunks_exact(3) {
        protein.push(codon_amino_fast(codon[0], codon[1], codon[2]));
    }
    if table == 11
        && dna.len() >= 3
        && matches!(
            [
                dna[0].to_ascii_uppercase(),
                dna[1].to_ascii_uppercase(),
                dna[2].to_ascii_uppercase(),
            ],
            [b'T', b'T', b'G']
                | [b'C', b'T', b'G']
                | [b'A', b'T', b'T']
                | [b'A', b'T', b'C']
                | [b'A', b'T', b'A']
                | [b'A', b'T', b'G']
                | [b'G', b'T', b'G']
        )
        && !protein.is_empty()
    {
        protein[0] = b'M';
    }
    String::from_utf8(protein).expect("translation is ASCII")
}

/// 2-bit code of an (ASCII case-insensitive) A/C/G/T byte, 4 for anything else.
const BASE_CODE: [u8; 256] = {
    let mut table = [4u8; 256];
    table[b'A' as usize] = 0;
    table[b'C' as usize] = 1;
    table[b'G' as usize] = 2;
    table[b'T' as usize] = 3;
    table[b'a' as usize] = 0;
    table[b'c' as usize] = 1;
    table[b'g' as usize] = 2;
    table[b't' as usize] = 3;
    table
};

/// `codon_amino` for all 64 A/C/G/T codons, generated from it at compile time.
const CODON_TABLE: [u8; 64] = {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut table = [0u8; 64];
    let mut index = 0;
    while index < 64 {
        table[index] = codon_amino([BASES[index >> 4], BASES[(index >> 2) & 3], BASES[index & 3]]);
        index += 1;
    }
    table
};

/// Exactly `codon_amino` of the upper-cased bytes: every codon not made of
/// A/C/G/T (any case) is 'X' there too.
#[inline(always)]
fn codon_amino_fast(first: u8, second: u8, third: u8) -> u8 {
    let (a, b, c) = (
        BASE_CODE[first as usize],
        BASE_CODE[second as usize],
        BASE_CODE[third as usize],
    );
    if (a | b | c) & 4 != 0 {
        b'X'
    } else {
        CODON_TABLE[((a as usize) << 4) | ((b as usize) << 2) | c as usize]
    }
}

#[inline]
const fn codon_amino(codon: [u8; 3]) -> u8 {
    match &codon {
        b"TTT" | b"TTC" => b'F',
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => b'L',
        b"ATT" | b"ATC" | b"ATA" => b'I',
        b"ATG" => b'M',
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => b'V',
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => b'S',
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => b'P',
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => b'T',
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => b'A',
        b"TAT" | b"TAC" => b'Y',
        b"TAA" | b"TAG" | b"TGA" => b'*',
        b"CAT" | b"CAC" => b'H',
        b"CAA" | b"CAG" => b'Q',
        b"AAT" | b"AAC" => b'N',
        b"AAA" | b"AAG" => b'K',
        b"GAT" | b"GAC" => b'D',
        b"GAA" | b"GAG" => b'E',
        b"TGT" | b"TGC" => b'C',
        b"TGG" => b'W',
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => b'R',
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => b'G',
        _ => b'X', // Unknown codon
    }
}

/// Reference translation for any (including non-ASCII) input.
fn translate_str(dna: &str, table: usize) -> String {
    let dna_upper = dna.to_uppercase();
    let mut protein = String::new();

    for codon_start in (0..dna_upper.len()).step_by(3) {
        if codon_start + 3 > dna_upper.len() {
            break;
        }

        let codon = &dna_upper[codon_start..codon_start + 3];
        let aa = match codon {
            // Use standard bacterial translation
            "TTT" | "TTC" => "F",
            "TTA" | "TTG" | "CTT" | "CTC" | "CTA" | "CTG" => "L",
            "ATT" | "ATC" | "ATA" => "I",
            "ATG" => "M",
            "GTT" | "GTC" | "GTA" | "GTG" => "V",
            "TCT" | "TCC" | "TCA" | "TCG" | "AGT" | "AGC" => "S",
            "CCT" | "CCC" | "CCA" | "CCG" => "P",
            "ACT" | "ACC" | "ACA" | "ACG" => "T",
            "GCT" | "GCC" | "GCA" | "GCG" => "A",
            "TAT" | "TAC" => "Y",
            "TAA" | "TAG" | "TGA" => "*",
            "CAT" | "CAC" => "H",
            "CAA" | "CAG" => "Q",
            "AAT" | "AAC" => "N",
            "AAA" | "AAG" => "K",
            "GAT" | "GAC" => "D",
            "GAA" | "GAG" => "E",
            "TGT" | "TGC" => "C",
            "TGG" => "W",
            "CGT" | "CGC" | "CGA" | "CGG" | "AGA" | "AGG" => "R",
            "GGT" | "GGC" | "GGA" | "GGG" => "G",
            _ => "X", // Unknown codon
        };
        protein.push_str(aa);
    }

    if table == 11
        && dna_upper.len() >= 3
        && matches!(
            &dna_upper[..3],
            "TTG" | "CTG" | "ATT" | "ATC" | "ATA" | "ATG" | "GTG"
        )
        && !protein.is_empty()
    {
        protein.replace_range(..1, "M");
    }
    protein
}

/// Reverse complement a DNA sequence
static COMPLEMENT_LUT: [u8; 256] = {
    let mut lut = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        lut[i] = i as u8;
        i += 1;
    }
    lut[b'A' as usize] = b'T';
    lut[b'T' as usize] = b'A';
    lut[b'C' as usize] = b'G';
    lut[b'G' as usize] = b'C';
    lut[b'a' as usize] = b't';
    lut[b't' as usize] = b'a';
    lut[b'c' as usize] = b'g';
    lut[b'g' as usize] = b'c';
    lut
};

pub fn reverse_complement(dna: &str) -> String {
    if !dna.is_ascii() {
        return reverse_complement_chars(dna);
    }
    // Byte-level LUT fast path; identical to the char-level version for ASCII.
    let src = dna.as_bytes();
    let mut out = Vec::with_capacity(src.len());
    for &b in src.iter().rev() {
        out.push(COMPLEMENT_LUT[usize::from(b)]);
    }
    // SAFETY: input is ASCII and COMPLEMENT_LUT maps every ASCII byte to an ASCII byte.
    unsafe { String::from_utf8_unchecked(out) }
}

fn reverse_complement_chars(dna: &str) -> String {
    dna.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            'a' => 't',
            't' => 'a',
            'c' => 'g',
            'g' => 'c',
            _ => c,
        })
        .collect()
}

/// Parse GFF3 and extract gene sequences
pub fn get_gene_sequences(
    gff_file_name: &str,
    file_number: usize,
    filter_seqs: bool,
    table: usize,
) -> Result<(HashMap<String, GeneRecord>, Vec<GeneRecord>)> {
    let protein_list = get_gene_list(gff_file_name, file_number, filter_seqs, table)?;
    let sequence_dictionary = protein_list
        .iter()
        .map(|record| (record.id.clone(), record.clone()))
        .collect();
    Ok((sequence_dictionary, protein_list))
}

/// Parse GFF3 and extract gene records in clustering-id order, without the
/// per-id dictionary built by [`get_gene_sequences`].
pub fn get_gene_list(
    gff_file_name: &str,
    file_number: usize,
    filter_seqs: bool,
    table: usize,
) -> Result<Vec<GeneRecord>> {
    let content = std::fs::read_to_string(gff_file_name)
        .with_context(|| format!("Failed to read GFF file: {}", gff_file_name))?;

    // Equivalent to splitting on "##FASTA" and requiring exactly two parts
    // (removing commas cannot create or destroy "##FASTA").
    let mut markers = memchr::memmem::find_iter(content.as_bytes(), b"##FASTA");
    let (Some(marker), None) = (markers.next(), markers.next()) else {
        anyhow::bail!("GFF file must have exactly one ##FASTA section");
    };

    let raw_gff = &content[..marker];
    let raw_fasta = &content[marker + "##FASTA".len()..];
    let gff_owned: std::borrow::Cow<'_, str> = if memchr::memchr(b',', raw_gff.as_bytes()).is_some() {
        raw_gff.replace(',', "").into()
    } else {
        raw_gff.into()
    };
    let fasta_owned: std::borrow::Cow<'_, str> = if memchr::memchr(b',', raw_fasta.as_bytes()).is_some() {
        raw_fasta.replace(',', "").into()
    } else {
        raw_fasta.into()
    };
    let gff_section: &str = &gff_owned;
    let fasta_section: &str = &fasta_owned;

    // Parse FASTA sequences with preallocated buffers.
    let mut sequences: crate::reference::fxhash::HashMap<String, String> = Default::default();
    {
        let fb = fasta_section.as_bytes();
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
            let hdr = &fasta_section[hdr_start + 1..hdr_end];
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
                let mut seq_bytes = Vec::with_capacity(raw.len());
                let mut p = 0usize;
                while p < raw.len() {
                    let nl = memchr::memchr(b'\n', &raw[p..]).map_or(raw.len(), |r| p + r);
                    seq_bytes.extend_from_slice(raw[p..nl].trim_ascii());
                    p = if nl < raw.len() { nl + 1 } else { raw.len() };
                }
                // SAFETY: fasta_section is valid UTF-8 and we only stripped ASCII whitespace.
                let seq = unsafe { String::from_utf8_unchecked(seq_bytes) };
                sequences.insert(id, seq);
            }
            fpos = seq_end;
        }
    }

    // Parse GFF entries
    let mut scaffold_genes: BTreeMap<String, Vec<(usize, GeneRecord)>> = BTreeMap::new();
    let mut scaffold_order = Vec::new();

    for cds in gff_cds(gff_section, false)? {
        let (seqid, start, end) = (cds.seqid, cds.start, cds.end);
        if cds.first_part.phase != "0" {
            if filter_seqs {
                continue;
            } else {
                anyhow::bail!("Frame shifts not supported");
            }
        }

        // Parse attributes
        let gene_id = cds.id.unwrap_or_default().to_owned();
        let mut gene_name = String::new();
        let mut product = String::new();

        for attr in cds.attributes.split(';') {
            let attr = attr.trim();
            if attr.starts_with("gene=") {
                gene_name = attr[5..].to_string();
            } else if attr.starts_with("product=") {
                product = attr[8..].to_string();
            } else if attr.starts_with("name=") && gene_name.is_empty() {
                gene_name = attr[5..].to_string();
            }
        }

        // Get sequence
        let scaffold_seq = sequences.get(seqid);
        if scaffold_seq.is_none() {
            if filter_seqs {
                continue;
            } else {
                anyhow::bail!("Sequence ID not found: {}", seqid);
            }
        }

        let scaffold_seq = scaffold_seq.unwrap();
        // Bakta records a gene that crosses the origin of a circular contig
        // as end = length + the bases that continue from position 1. A linear
        // slice cannot represent that, so the CDS is left out of the pangenome
        // and the rest of the file is kept.
        if end > scaffold_seq.len() {
            log::warn!(
                "Skipping CDS {} on {} at {}..{}: end is past the contig ({} bp)",
                gene_id,
                seqid,
                start,
                end,
                scaffold_seq.len()
            );
            continue;
        }
        let mut gene_seq = String::new();
        let mut valid_phase = true;
        for part in std::iter::once(&cds.first_part).chain(cds.extra_parts.iter()) {
            // Internal phases describe the codon crossing a junction; its bases
            // are retained, including any overlap specified by a frameshift CDS.
            let expected_phase = ["0", "2", "1"][gene_seq.len() % 3];
            if part.phase != expected_phase {
                valid_phase = false;
                break;
            }
            let segment = &scaffold_seq[part.start - 1..part.end];
            if cds.strand == "-" {
                gene_seq.push_str(&reverse_complement(segment));
            } else {
                gene_seq.push_str(segment);
            }
        }
        if !valid_phase {
            if filter_seqs {
                continue;
            }
            anyhow::bail!("Inconsistent GFF CDS phase for {}", gene_id);
        }

        // Validate sequence
        if gene_seq.len() % 3 != 0 || gene_seq.len() < 34 {
            if filter_seqs {
                continue;
            } else {
                anyhow::bail!("Invalid gene length: {}", gene_id);
            }
        }

        let protein_seq = translate(&gene_seq, table);

        // Check for premature stop codons
        if protein_seq[..protein_seq.len().saturating_sub(1)].contains('*') {
            if filter_seqs {
                continue;
            } else {
                anyhow::bail!("Premature stop codon in: {}", gene_id);
            }
        }

        let record = GeneRecord {
            id: gene_id.clone(),
            annotation_id: gene_id,
            name: gene_name,
            description: product,
            scaffold: seqid.to_string(),
            start,
            dna_sequence: gene_seq,
            protein_sequence: protein_seq.trim_end_matches('*').to_string(),
        };

        if !scaffold_genes.contains_key(seqid) {
            scaffold_order.push(seqid.to_string());
        }
        scaffold_genes
            .entry(seqid.to_string())
            .or_insert_with(Vec::new)
            .push((start, record));
    }

    // Sort genes by position and assign clustering IDs. Ids are unique
    // (file, scaffold, index), so the list has one record per id.
    let mut protein_list = Vec::new();

    let mut scaff_count = 0;
    for scaffold in scaffold_order {
        let mut genes = scaffold_genes.remove(&scaffold).unwrap();
        genes.sort_by_key(|(start, _)| *start);

        for (gene_index, (_start, mut record)) in genes.into_iter().enumerate() {
            record.id = format!("{}_{}_{}", file_number, scaff_count, gene_index);
            protein_list.push(record);
        }
        scaff_count += 1;
    }

    if protein_list.is_empty() {
        anyhow::bail!("No valid sequences found in GFF");
    }

    Ok(protein_list)
}

/// Write sequences to FASTA files and CSV
pub fn output_files(
    _dna_dict: &HashMap<String, GeneRecord>,
    protein_list: &[GeneRecord],
    prot_file: &str,
    dna_file: &str,
    csv_file: &str,
    gff_filename: &str,
) -> Result<()> {
    // Write protein sequences directly without per-record heap allocations
    {
        let mut writer = std::io::BufWriter::with_capacity(256 * 1024, File::create(prot_file)?);
        for record in protein_list {
            writer.write_all(b">")?;
            writer.write_all(record.id.as_bytes())?;
            writer.write_all(b"
")?;
            writer.write_all(record.protein_sequence.as_bytes())?;
            writer.write_all(b"
")?;
        }
        writer.flush()?;
    }

    // Write DNA sequences directly without per-record heap allocations
    {
        let mut writer = std::io::BufWriter::with_capacity(256 * 1024, File::create(dna_file)?);
        for record in protein_list {
            writer.write_all(b">")?;
            writer.write_all(record.id.as_bytes())?;
            writer.write_all(b"
")?;
            writer.write_all(record.dna_sequence.as_bytes())?;
            writer.write_all(b"
")?;
        }
        writer.flush()?;
    }

    // Write CSV metadata
    {
        let mut file = std::io::BufWriter::with_capacity(256 * 1024, File::create(csv_file)?);
        writeln!(
            file,
            "gff_file,scaffold_name,clustering_id,annotation_id,prot_sequence,dna_sequence,gene_name,description"
        )?;

        let gff_name = Path::new(gff_filename)
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("");

        for record in protein_list {
            writeln!(
                file,
                "{},{},{},{},{},{},{},{}",
                gff_name,
                record.scaffold,
                record.id,
                record.annotation_id,
                record.protein_sequence,
                record.dna_sequence,
                record.name,
                record.description
            )?;
        }
        file.flush()?;
    }

    Ok(())
}

/// Process all Prokka input files
pub fn process_prokka_input(
    input_files: &[String],
    filter_invalid: bool,
    codon_table: usize,
) -> Result<Vec<HashMap<String, GeneRecord>>> {
    let mut all_genes = Vec::new();

    for (i, input_file) in input_files.iter().enumerate() {
        let (genes, _proteins) = get_gene_sequences(input_file, i, filter_invalid, codon_table)?;
        all_genes.push(genes);
    }

    Ok(all_genes)
}

#[cfg(test)]
mod tests {
    #[test]
    fn codon_lookup_matches_match_table_for_every_byte_triple() {
        for first in 0..=255u8 {
            for second in 0..=255u8 {
                for third in 0..=255u8 {
                    assert_eq!(
                        super::codon_amino_fast(first, second, third),
                        super::codon_amino([
                            first.to_ascii_uppercase(),
                            second.to_ascii_uppercase(),
                            third.to_ascii_uppercase(),
                        ]),
                        "{first} {second} {third}"
                    );
                }
            }
        }
    }

    use super::*;

    #[test]
    fn test_translate() {
        assert_eq!(translate("ATGGCCTAG", 11), "MA*");
        assert_eq!(translate("ATGAAATAG", 11), "MK*");
    }

    #[test]
    fn byte_paths_match_reference_implementations() {
        let alphabet = b"ACGTacgtNnRYXE*-";
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        for length in 0..200 {
            for _ in 0..20 {
                let dna: String = (0..length)
                    .map(|_| {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        alphabet[state as usize % alphabet.len()] as char
                    })
                    .collect();
                for table in [1, 4, 11] {
                    assert_eq!(translate(&dna, table), translate_str(&dna, table), "{dna}");
                }
                assert_eq!(reverse_complement(&dna), reverse_complement_chars(&dna));
            }
        }
        for dna in ["ATGß", "ÄTGAAA", "ttgaaataa", "ctg", "GTGAAATAG"] {
            assert_eq!(translate(dna, 11), translate_str(dna, 11));
            assert_eq!(reverse_complement(dna), reverse_complement_chars(dna));
        }
    }

    #[test]
    fn multipart_cds_rejects_conflicting_rows() {
        let row = "ctg\ttest\tCDS\t1\t36\t.\t+\t0\tID=x;Parent=a";
        for other in [
            row.to_owned(),
            row.replace("ctg", "other"),
            row.replace("1\t36", "50\t85")
                .replace("Parent=a", "Parent=b"),
        ] {
            let gff = format!("{row}\n{other}\n");
            let err = gff_cds(&gff, true)
                .err()
                .expect("expected duplicate ID error");
            assert!(err.to_string().contains("Duplicate GFF annotation ID x"));
        }
    }

    #[test]
    fn overhanging_cds_is_skipped_and_the_rest_of_the_file_is_kept() {
        let dna = format!("ATG{}TAA", "A".repeat(30));
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("sample.gff");
        std::fs::write(
            &path,
            format!(
                "##gff-version 3\n\
                 contig\tBakta\tCDS\t1\t{length}\t.\t+\t0\tID=keep;gene=okA\n\
                 contig\tBakta\tCDS\t20\t{past}\t.\t+\t0\tID=KPN_05291;gene=wrapA\n\
                 ##FASTA\n\
                 >contig\n\
                 {dna}\n",
                length = dna.len(),
                past = dna.len() + 14,
            ),
        )
        .unwrap();

        let genes = get_gene_list(path.to_str().unwrap(), 0, false, 11).unwrap();

        assert_eq!(genes.len(), 1);
        assert_eq!(genes[0].annotation_id, "keep");
        assert_eq!(genes[0].dna_sequence.len(), 36);
    }

    #[test]
    fn test_reverse_complement() {
        assert_eq!(reverse_complement("ACGT"), "ACGT");
        assert_eq!(reverse_complement("AAAA"), "TTTT");
        assert_eq!(reverse_complement("ATCG"), "CGAT");
    }
}
