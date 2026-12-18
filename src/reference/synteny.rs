//! Sequence-only tail screening from Rustaroo; no family or graph construction.

use super::fxhash::HashMap;

const ALPHABET: usize = 20;
const KMER_BUCKETS: usize = ALPHABET * ALPHABET * ALPHABET * ALPHABET; // 160_000

#[inline]
pub(crate) fn aa_code(residue: u8) -> Option<usize> {
    match residue {
        b'A' => Some(0),
        b'C' => Some(1),
        b'D' => Some(2),
        b'E' => Some(3),
        b'F' => Some(4),
        b'G' => Some(5),
        b'H' => Some(6),
        b'I' => Some(7),
        b'K' => Some(8),
        b'L' => Some(9),
        b'M' => Some(10),
        b'N' => Some(11),
        b'P' => Some(12),
        b'Q' => Some(13),
        b'R' => Some(14),
        b'S' => Some(15),
        b'T' => Some(16),
        b'V' => Some(17),
        b'W' => Some(18),
        b'Y' => Some(19),
        _ => None,
    }
}

#[inline]
pub(crate) fn pack_dense_4mer(w: &[u8]) -> Option<usize> {
    let c0 = aa_code(w[0])?;
    let c1 = aa_code(w[1])?;
    let c2 = aa_code(w[2])?;
    let c3 = aa_code(w[3])?;
    Some(((c0 * ALPHABET + c1) * ALPHABET + c2) * ALPHABET + c3)
}

/// Flat CSR 4-mer index storing (cluster_id, position) for every packable
/// 4-mer of every representative protein. Eliminates per-candidate LongIndex
/// binary searches in matches_other_gene by producing exact (id, diagonal)
/// votes directly from a single pass over the query peptide's 4-mers.
pub(crate) struct FusionIndex {
    offsets: Box<[u32]>,
    entries: Box<[(u32, u32)]>,
    packable: Box<[bool]>,
}

impl FusionIndex {
    pub(crate) fn new(reps: &HashMap<u32, Vec<u8>>, cluster_ids: &[u32]) -> Self {
        let id_bound = cluster_ids
            .iter()
            .map(|&id| id as usize + 1)
            .max()
            .unwrap_or(0);
        let mut counts = vec![0u32; KMER_BUCKETS];
        let mut packable = vec![false; id_bound];
        let mut total = 0usize;

        for &id in cluster_ids {
            let protein = &reps[&id];
            if protein.len() < 4 {
                continue;
            }
            let mut all_ok = true;
            for w in protein.windows(4) {
                if let Some(key) = pack_dense_4mer(w) {
                    counts[key] += 1;
                    total += 1;
                } else {
                    all_ok = false;
                }
            }
            packable[id as usize] = all_ok;
        }

        let mut offsets = vec![0u32; KMER_BUCKETS + 1];
        let mut acc = 0u32;
        for i in 0..KMER_BUCKETS {
            offsets[i] = acc;
            acc = acc.wrapping_add(counts[i]);
        }
        offsets[KMER_BUCKETS] = acc;

        let mut cursor = offsets[..KMER_BUCKETS].to_vec();
        let mut entries = vec![(0u32, 0u32); total];
        for &id in cluster_ids {
            let protein = &reps[&id];
            if protein.len() < 4 {
                continue;
            }
            for (pos, w) in protein.windows(4).enumerate() {
                if let Some(key) = pack_dense_4mer(w) {
                    let slot = cursor[key] as usize;
                    cursor[key] += 1;
                    entries[slot] = (id, pos as u32);
                }
            }
        }

        Self {
            offsets: offsets.into_boxed_slice(),
            entries: entries.into_boxed_slice(),
            packable: packable.into_boxed_slice(),
        }
    }

    #[inline]
    pub(crate) fn is_packable(&self, id: u32) -> bool {
        self.packable.get(id as usize).copied().unwrap_or(false)
    }

    #[inline]
    pub(crate) fn postings(&self, key: usize) -> &[(u32, u32)] {
        let start = self.offsets[key] as usize;
        let end = self.offsets[key + 1] as usize;
        &self.entries[start..end]
    }
}

pub(crate) type Composition = [u32; 32];

pub(crate) fn composition(sequence: &[u8]) -> Composition {
    let mut counts = [0u32; 32];
    for &residue in sequence {
        counts[(residue & 31) as usize] += 1;
    }
    counts
}

pub(crate) fn composition_bound(a: &Composition, b: &Composition) -> usize {
    a.iter().zip(b).map(|(x, y)| (*x).min(*y) as usize).sum()
}
