//! Sequence alignment utilities using edlib-style algorithms

use bio::pattern_matching::myers::long::Myers;
#[cfg(test)]
use bio::pattern_matching::myers::MyersBuilder;
#[cfg(test)]
use once_cell::sync::Lazy;
use once_cell::sync::OnceCell;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RefindAlignment {
    pub distance: usize,
    pub start: usize,
    pub end: usize,
    pub terminal_insertions: usize,
}

pub(crate) enum ExactCheck {
    Dominant([Option<RefindAlignment>; 2]),
    Partial([Option<RefindAlignment>; 2]),
}

#[derive(Clone, Copy, Debug, Hash, PartialEq, Eq)]
pub(crate) enum WindowFilter {
    Full,
    HighIdentity,
    HighCoverage,
    Identity80,
}

#[derive(Clone, Copy, Default)]
pub(crate) struct HighIdentitySpans {
    pub(crate) spans: [(usize, usize); 3],
    pub(crate) len: u8,
}

impl HighIdentitySpans {
    #[inline]
    pub(crate) const fn empty() -> Self {
        Self { spans: [(0, 0); 3], len: 0 }
    }

    #[inline]
    pub(crate) const fn single(lo: usize, hi: usize) -> Self {
        Self { spans: [(lo, hi), (0, 0), (0, 0)], len: 1 }
    }

    #[inline]
    pub(crate) fn is_empty(&self) -> bool {
        self.len == 0
    }

    #[inline]
    pub(crate) fn as_slice(&self) -> &[(usize, usize)] {
        &self.spans[..self.len as usize]
    }

    fn from_raw(raw: &mut [(usize, usize)]) -> Self {
        if raw.is_empty() {
            return Self::empty();
        }
        raw.sort_unstable_by_key(|&(lo, _)| lo);
        let mut out = [(0usize, 0usize); 3];
        let mut out_len = 0usize;
        for &(lo, hi) in raw.iter() {
            if out_len > 0 && lo <= out[out_len - 1].1.saturating_add(2) {
                out[out_len - 1].1 = out[out_len - 1].1.max(hi);
            } else {
                out[out_len] = (lo, hi);
                out_len += 1;
            }
        }
        Self { spans: out, len: out_len as u8 }
    }
}

struct IdentityTiles {
    bits: Box<[u64]>,
    edge_width: usize,
    window_tiles: usize,
    edge_tiles: usize,
    edge_hits: usize,
    interior_hits: usize,
    max_edits: usize,
}

impl IdentityTiles {
    fn new(query: &[u8], limit: usize) -> Self {
        let tiles = |m: usize| m.saturating_sub(11) / 12;
        let intact = |m: usize| tiles(m).saturating_sub(m / 50);
        let len = query.len();
        let min = len / 5 + 1;
        let required = intact(min).min(intact(min.div_ceil(50) * 50));
        let first_span = (len - len / 2).saturating_sub(limit);
        let edits = (len + limit) / 50;
        let edge_hits = required.min(tiles(first_span).saturating_sub(edits));
        let interior_hits = tiles(len.saturating_sub(limit)).saturating_sub(edits);
        let words = (len / 4).clamp(64, 512).next_power_of_two();
        let edge_tiles = (len + limit).div_ceil(12);
        let mut index = Self {
            bits: vec![0; words].into_boxed_slice(),
            edge_width: edge_tiles * 12,
            window_tiles: edge_tiles + 1,
            edge_tiles,
            edge_hits,
            interior_hits,
            max_edits: edits,
        };
        for tile in query.windows(12) {
            let (slot, mask) = index.key(tile);
            index.bits[slot] |= mask;
        }
        index
    }

    #[inline(always)]
    fn key(&self, tile: &[u8]) -> (usize, u64) {
        let a = u64::from_le_bytes(tile[..8].try_into().unwrap());
        let b = u64::from_le_bytes(tile[4..12].try_into().unwrap());
        let h = (a.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ b).wrapping_mul(0x517c_c1b7_2722_0a95);
        let mask = (1 << (h >> 58)) | (1 << ((h >> 52) & 63)) | (1 << ((h >> 46) & 63));
        ((h >> 32) as usize & (self.bits.len() - 1), mask)
    }

    #[inline(always)]
    unsafe fn hit_ptr(&self, ptr: *const u8) -> bool {
        let a = (ptr as *const u64).read_unaligned().to_le();
        let b = (ptr.add(4) as *const u64).read_unaligned().to_le();
        let h = (a.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ b).wrapping_mul(0x517c_c1b7_2722_0a95);
        let mask = (1u64 << (h >> 58)) | (1u64 << ((h >> 52) & 63)) | (1u64 << ((h >> 46) & 63));
        let slot = (h >> 32) as usize & (self.bits.len() - 1);
        (*self.bits.get_unchecked(slot) & mask) == mask
    }

    /// Exact rejection and tight disjoint bounding spans within core.
    fn locate_spans(&self, core: &[u8], scratch: &mut Vec<u32>) -> HighIdentitySpans {
        if self.edge_hits == 0 {
            return HighIdentitySpans::single(0, core.len());
        }
        let n_tiles = core.len() / 12;
        if n_tiles == 0 {
            return HighIdentitySpans::empty();
        }
        let short_core = core.len() <= 2 * self.edge_width;
        let min_req = if short_core {
            self.edge_hits
        } else {
            self.edge_hits.min(self.interior_hits)
        };
        if n_tiles < min_req {
            return HighIdentitySpans::empty();
        }
        let base = core.as_ptr();
        if short_core {
            let mut total_hits = 0usize;
            for idx in 0..n_tiles {
                // SAFETY: idx * 12 + 12 <= core.len()
                total_hits += usize::from(unsafe { self.hit_ptr(base.add(idx * 12)) });
                if total_hits >= min_req {
                    return HighIdentitySpans::single(0, core.len());
                }
                if total_hits + (n_tiles - 1 - idx) < min_req {
                    return HighIdentitySpans::empty();
                }
            }
            return HighIdentitySpans::empty();
        }
        scratch.clear();
        let mut idx = 0usize;
        let stop4 = n_tiles & !3;
        while idx < stop4 {
            // SAFETY: (idx + 3) * 12 + 12 <= core.len()
            let (h0, h1, h2, h3) = unsafe {
                let p = base.add(idx * 12);
                (
                    self.hit_ptr(p),
                    self.hit_ptr(p.add(12)),
                    self.hit_ptr(p.add(24)),
                    self.hit_ptr(p.add(36)),
                )
            };
            if h0 { scratch.push(idx as u32); }
            if h1 { scratch.push((idx + 1) as u32); }
            if h2 { scratch.push((idx + 2) as u32); }
            if h3 { scratch.push((idx + 3) as u32); }
            idx += 4;
            if scratch.len() + (n_tiles - idx) < min_req {
                return HighIdentitySpans::empty();
            }
        }
        while idx < n_tiles {
            // SAFETY: idx * 12 + 12 <= core.len()
            if unsafe { self.hit_ptr(base.add(idx * 12)) } {
                scratch.push(idx as u32);
            }
            idx += 1;
            if scratch.len() + (n_tiles - idx) < min_req {
                return HighIdentitySpans::empty();
            }
        }
        if scratch.len() < min_req {
            return HighIdentitySpans::empty();
        }

        let mut raw = [(0usize, 0usize); 3];
        let mut raw_len = 0usize;

        // Left edge (may use prefix E padding).
        let left_n = self.edge_tiles.min(n_tiles);
        let left_sum = scratch.partition_point(|&t| (t as usize) < left_n);
        if left_sum >= self.edge_hits {
            let hi = (left_n * 12 + 12).min(core.len());
            if hi > 0 {
                raw[raw_len] = (0, hi);
                raw_len += 1;
            }
        }

        // Interior sliding window of width window_tiles via O(hits) two-pointer scan.
        if self.interior_hits == 0 {
            return HighIdentitySpans::single(0, core.len());
        }
        let mut int_min = usize::MAX;
        let mut int_max = 0usize;
        let w = self.window_tiles.min(n_tiles);
        let mut l = 0usize;
        for r in 0..scratch.len() {
            let tr = scratch[r] as usize;
            while tr - (scratch[l] as usize) >= w {
                l += 1;
            }
            if r - l + 1 >= self.interior_hits {
                let s_min = (tr + 1).saturating_sub(w);
                let l_max = r + 1 - self.interior_hits;
                let end_max = (scratch[l_max] as usize + w).min(n_tiles);
                int_min = int_min.min(s_min * 12);
                int_max = int_max.max((end_max * 12 + 12).min(core.len()));
            }
        }
        if int_min < int_max {
            raw[raw_len] = (int_min, int_max);
            raw_len += 1;
        }

        // Right edge (may use suffix E padding; include +1 tile for core.len() % 12).
        let right_n = (self.edge_tiles + 1).min(n_tiles);
        let right_start = n_tiles - right_n;
        let right_sum = scratch.len() - scratch.partition_point(|&t| (t as usize) < right_start);
        if right_sum >= self.edge_hits {
            let lo = right_start * 12;
            if lo < core.len() {
                raw[raw_len] = (lo, core.len());
                raw_len += 1;
            }
        }

        HighIdentitySpans::from_raw(&mut raw[..raw_len])
    }

    #[allow(dead_code)]
    fn possible(&self, core: &[u8]) -> bool {
        let mut tmp = Vec::new();
        !self.locate_spans(core, &mut tmp).is_empty()
    }
}

// Bits 1 and 2 are distinct for A, C, G and T.
#[cfg(test)]
fn quad(s: &[u8]) -> u8 {
    ((s[0] & 6) >> 1) | ((s[1] & 6) << 1) | ((s[2] & 6) << 3) | ((s[3] & 6) << 5)
}

#[cfg(test)]
static QUAD_ADVANCE: Lazy<[[u8; 256]; 256]> = Lazy::new(|| {
    std::array::from_fn(|target| {
        std::array::from_fn(|query| {
            let mut matched = 0;
            for i in 0..4 {
                if (target >> (2 * i)) & 3 == (query >> (2 * matched)) & 3 {
                    matched += 1;
                }
            }
            matched
        })
    })
});

fn refind_equal(a: u8, b: u8) -> bool {
    a == b
        || (b"ACGT".contains(&a) && b"NE".contains(&b))
        || (b"NE".contains(&a) && b"ACGT".contains(&b))
}

pub(crate) struct RefindMatcher {
    query: Box<[u8]>,
    length: usize,
    matches_padding: bool,
    unmatched_tail: Option<usize>,
    tiles: OnceCell<IdentityTiles>,
    #[cfg(test)]
    quads: OnceCell<Box<[u8]>>,
    #[cfg(test)]
    matcher: Myers<u64>,
    forward: OnceCell<GlobalPattern>,
    reverse: OnceCell<GlobalPattern>,
    // Prebuilt substring searchers: the needles are fixed per query, so
    // building them once replaces the searcher setup on every window.
    prefix_finder: OnceCell<memchr::memmem::Finder<'static>>,
    query_finder: OnceCell<memchr::memmem::Finder<'static>>,
}

#[derive(Clone, Copy)]
struct GlobalState {
    positive: u64,
    negative: u64,
    distance: usize,
}

struct GlobalPattern {
    slots: [u16; 256],
    masks: Box<[u64]>,
    blocks: usize,
    last_shift: u32,
    last_boundary: u64,
    last_used: u64,
    length: usize,
}

impl GlobalPattern {
    fn new(query: impl ExactSizeIterator<Item = u8> + Clone) -> Self {
        fn matching_bytes(base: u8) -> impl Iterator<Item = u8> {
            let equivalents: &[u8] = match base {
                b'A' | b'C' | b'G' | b'T' => b"NE",
                b'N' | b'E' => b"ACGT",
                _ => b"",
            };
            std::iter::once(base).chain(equivalents.iter().copied())
        }

        let length = query.len();
        let block_count = length.div_ceil(64);
        let mut slots = [0u16; 256];
        let mut slot_count = 1u16;
        for symbol in query.clone().flat_map(matching_bytes) {
            let slot = &mut slots[usize::from(symbol)];
            if *slot == 0 {
                *slot = slot_count;
                slot_count += 1;
            }
        }
        let mut masks = vec![0u64; usize::from(slot_count) * block_count].into_boxed_slice();
        for (i, base) in query.enumerate() {
            let bit = 1u64 << (i % 64);
            for symbol in matching_bytes(base) {
                let slot = usize::from(slots[usize::from(symbol)]);
                masks[slot * block_count + i / 64] |= bit;
            }
        }
        let last_width = (length - (block_count - 1) * 64).min(64);
        let last_shift = (last_width - 1) as u32;
        let last_boundary = 1u64 << last_shift;
        let last_used = (last_boundary << 1).wrapping_sub(1);
        Self {
            slots,
            masks,
            blocks: block_count,
            last_shift,
            last_boundary,
            last_used,
            length,
        }
    }

    #[inline(always)]
    fn boundary(&self, block: usize) -> u64 {
        if block + 1 == self.blocks {
            self.last_boundary
        } else {
            1u64 << 63
        }
    }

    #[inline(always)]
    fn used(&self, block: usize) -> u64 {
        if block + 1 == self.blocks {
            self.last_used
        } else {
            u64::MAX
        }
    }

    fn reset(&self, states: &mut Vec<GlobalState>) {
        states.clear();
        for block in 0..self.blocks {
            states.push(GlobalState {
                positive: u64::MAX,
                negative: 0,
                distance: ((block + 1) * 64).min(self.length),
            });
        }
    }

    fn reset_after_padding(&self, states: &mut Vec<GlobalState>, prefix: usize, global: bool) {
        self.reset(states);
        if prefix == 0 {
            return;
        }
        for (block, state) in states.iter_mut().enumerate() {
            let matched = prefix.saturating_sub(block * 64).min(64);
            state.positive = u64::MAX.checked_shl(matched as u32).unwrap_or(0);
            if global {
                state.negative = !state.positive;
                state.distance = state.distance.abs_diff(prefix);
            } else {
                state.distance = state.distance.saturating_sub(prefix);
            }
        }
    }

    #[cfg(test)]
    fn advance(&self, states: &mut [GlobalState], base: u8) -> usize {
        self.advance_range(states, base, 0, self.blocks)
    }

    #[inline(always)]
    fn advance_range(
        &self,
        states: &mut [GlobalState],
        base: u8,
        low: usize,
        high: usize,
    ) -> usize {
        let block_count = self.blocks;
        let start = usize::from(self.slots[usize::from(base)]) * block_count;
        let masks = &self.masks[start..start + block_count];
        let (mut positive_carry, mut negative_carry) = (1, 0);
        let full_end = high.min(block_count - 1);
        if low < full_end {
            for (&equal, state) in masks[low..full_end]
                .iter()
                .zip(states[low..full_end].iter_mut())
            {
                (positive_carry, negative_carry) =
                    advance_block_bits(state, equal, 63, positive_carry, negative_carry);
            }
        }
        if high == block_count {
            let last = block_count - 1;
            advance_block_bits(
                &mut states[last],
                masks[last],
                self.last_shift,
                positive_carry,
                negative_carry,
            );
        }
        states[high - 1].distance
    }
}

/// The same block step as `advance_refind_block`, with the incoming and
/// outgoing horizontal delta carried as two 0/1 words (positive, negative)
/// and the boundary row given as a bit index. Feeding the bits straight into
/// the shifts and masks avoids the sign tests and conversions of the `i8`
/// carry on the hot path; the arithmetic, and so every result, is identical.
#[inline(always)]
fn advance_block_bits(
    state: &mut GlobalState,
    equal: u64,
    shift: u32,
    positive_carry: u64,
    negative_carry: u64,
) -> (u64, u64) {
    let vertical = equal | state.negative;
    let equal = equal | negative_carry;
    let horizontal =
        ((equal & state.positive).wrapping_add(state.positive) ^ state.positive) | equal;
    let positive = state.negative | !(horizontal | state.positive);
    let negative = state.positive & horizontal;
    // At most one of the two boundary bits is set (positive and negative
    // horizontal deltas are disjoint).
    let positive_out = (positive >> shift) & 1;
    let negative_out = (negative >> shift) & 1;
    state.distance = state
        .distance
        .wrapping_add(positive_out as usize)
        .wrapping_sub(negative_out as usize);
    let positive = (positive << 1) | positive_carry;
    let negative = (negative << 1) | negative_carry;
    state.positive = negative | !(vertical | positive);
    state.negative = positive & vertical;
    (positive_out, negative_out)
}

#[inline]
fn advance_refind_block(state: &mut GlobalState, equal: u64, boundary: u64, carry: i8) -> i8 {
    let vertical = equal | state.negative;
    let equal = equal | u64::from(carry < 0);
    let horizontal =
        ((equal & state.positive).wrapping_add(state.positive) ^ state.positive) | equal;
    let mut positive = state.negative | !(horizontal | state.positive);
    let mut negative = state.positive & horizontal;
    let next_carry = i8::from(positive & boundary != 0) - i8::from(negative & boundary != 0);
    state.distance = state.distance.wrapping_add_signed(next_carry as isize);
    positive = (positive << 1) | u64::from(carry > 0);
    negative = (negative << 1) | u64::from(carry < 0);
    state.positive = negative | !(vertical | positive);
    state.negative = positive & vertical;
    next_carry
}

/// Cap retained DP traceback buffers per worker thread at 4 MiB so a single
/// rare giant gene (e.g. 15–30 kb) cannot pin 50–150 MiB on every thread.
const SCRATCH_RETAIN_BYTES: usize = 4 * 1024 * 1024;

#[derive(Clone, Copy)]
struct ColumnBand {
    offset: usize,
    low: u32,
    high: u32,
}

#[derive(Default)]
pub(crate) struct RefindScratch {
    states: Vec<GlobalState>,
    columns: Vec<GlobalState>,
    col_bands: Vec<ColumnBand>,
    previous: Vec<usize>,
    current: Vec<usize>,
    paths: Vec<u8>,
    row_offsets: Vec<usize>,
    row_starts: Vec<usize>,
    tile_hits: Vec<u32>,
}

impl RefindScratch {
    #[inline]
    fn release_oversized_columns(&mut self) {
        if self.columns.capacity() * std::mem::size_of::<GlobalState>() > SCRATCH_RETAIN_BYTES {
            self.columns = Vec::new();
        }
        if self.col_bands.capacity() * std::mem::size_of::<ColumnBand>() > SCRATCH_RETAIN_BYTES {
            self.col_bands = Vec::new();
        }
    }

    #[inline]
    fn release_oversized_paths(&mut self) {
        if self.paths.capacity() > SCRATCH_RETAIN_BYTES {
            self.paths = Vec::new();
        }
    }
    #[inline(always)]
    fn distance(&self, pattern: &GlobalPattern, row: usize, column: usize) -> usize {
        if row == 0 {
            return column;
        }
        if column == 0 {
            return row;
        }
        let block = (row - 1) / 64;
        let band = self.col_bands[column - 1];
        let low = band.low as usize;
        let high = band.high as usize;
        if block >= high {
            // Unstarted blocks retain their column-zero reset state, whose
            // decoded distance at `row` is identically `row`.
            return row;
        }
        debug_assert!(block >= low, "traceback read below active band");
        let state = self.columns[band.offset + (block - low)];
        let local_row = (row - 1) % 64 + 1;
        let above = if local_row == 64 {
            0
        } else {
            u64::MAX << local_row
        };
        let used = u64::MAX >> (64 - (pattern.length - block * 64).min(64));
        let mask = above & used;
        state.distance + (state.negative & mask).count_ones() as usize
            - (state.positive & mask).count_ones() as usize
    }
}

impl RefindMatcher {
    pub fn new(query: &[u8]) -> Option<Self> {
        if query.is_empty() {
            return None;
        }
        let unmatched_tail = query.iter().all(|b| b"ACGT".contains(b)).then(|| {
            b"ACGT"
                .iter()
                .map(|base| {
                    query
                        .iter()
                        .rev()
                        .position(|b| b == base)
                        .unwrap_or(query.len())
                })
                .max()
                .unwrap()
        });
        Some(Self {
            query: query.into(),
            length: query.len(),
            matches_padding: query.iter().all(|&base| refind_equal(base, b'E')),
            unmatched_tail,
            tiles: OnceCell::new(),
            #[cfg(test)]
            quads: OnceCell::new(),
            #[cfg(test)]
            matcher: {
                let mut builder = MyersBuilder::new();
                for base in b"ACGT" {
                    builder.ambig(*base, b"NE");
                }
                builder.ambig(b'N', b"ACGT");
                builder.ambig(b'E', b"ACGT");
                builder.build_long_64(query)
            },
            forward: OnceCell::new(),
            reverse: OnceCell::new(),
            prefix_finder: OnceCell::new(),
            query_finder: OnceCell::new(),
        })
    }

    pub(crate) fn window_filter(&self, threshold: f64, prop_match: f64) -> WindowFilter {
        if self.length < 12 || self.unmatched_tail.is_none() {
            WindowFilter::Full
        } else if threshold >= 0.98 && prop_match >= 0.2 {
            WindowFilter::HighIdentity
        } else if threshold >= 0.8 && prop_match >= 0.7 {
            WindowFilter::HighCoverage
        } else if threshold >= 0.8 {
            WindowFilter::Identity80
        } else {
            WindowFilter::Full
        }
    }

    // The earliest start excludes leading insertions. Before the last
    // column, trailing insertions cannot include the next base: matching it
    // would improve the optimum. Thus d - tail <= span / n <= (len + d) / n.
    fn window_limit(&self, filter: WindowFilter) -> usize {
        let n = match filter {
            WindowFilter::HighIdentity => 50,
            WindowFilter::HighCoverage | WindowFilter::Identity80 => 5,
            WindowFilter::Full => return self.length,
        };
        let tail = self.unmatched_tail.expect("unambiguous query");
        (self.length + n * tail).div_ceil(n - 1)
    }

    #[allow(dead_code)]
    pub(crate) fn possible_high_identity(&self, core: &[u8]) -> bool {
        self.tiles
            .get_or_init(|| {
                IdentityTiles::new(&self.query, self.window_limit(WindowFilter::HighIdentity))
            })
            .possible(core)
    }

    pub(crate) fn locate_high_identity(
        &self,
        core: &[u8],
        scratch: &mut RefindScratch,
    ) -> HighIdentitySpans {
        self.tiles
            .get_or_init(|| {
                IdentityTiles::new(&self.query, self.window_limit(WindowFilter::HighIdentity))
            })
            .locate_spans(core, &mut scratch.tile_hits)
    }

    pub(crate) fn align_high_identity_span(
        &self,
        core: &[u8],
        spans: HighIdentitySpans,
        skip_exact: bool,
        scratch: &mut RefindScratch,
        padded_buf: &mut String,
    ) -> Option<Option<RefindAlignment>> {
        if spans.is_empty() {
            return Some(None);
        }
        let padding = self.length / 2;
        if !skip_exact {
            if let Some(hit) = self.exact_match(core) {
                return Some(Some(hit));
            }
        }
        let slice = spans.as_slice();
        let total_bp: usize = slice.iter().map(|&(lo, hi)| hi - lo).sum();
        if total_bp * 10 >= core.len() * 9 {
            return None;
        }
        let limit = self.window_limit(WindowFilter::HighIdentity);
        let max_edits = self
            .tiles
            .get()
            .map_or((self.length + limit) / 50, |t| t.max_edits);

        let mut best_aln: Option<RefindAlignment> = None;
        let mut best_dist = usize::MAX;
        let mut cur_limit = limit;

        for &(lo, hi) in slice {
            let (sub, coord_offset, touches_right): (&[u8], usize, bool) = if lo > 0 && hi < core.len() {
                let sub_lo = lo - 1;
                let sub_hi = (hi + 1).min(core.len());
                (&core[sub_lo..sub_hi], padding + sub_lo, false)
            } else if lo == 0 && hi < core.len() {
                let sub_hi = (hi + 1).min(core.len());
                padded_buf.clear();
                padded_buf.extend(std::iter::repeat('E').take(padding));
                padded_buf.push_str(std::str::from_utf8(&core[..sub_hi]).expect("utf8"));
                (padded_buf.as_bytes(), 0, false)
            } else if lo > 0 && hi == core.len() {
                let sub_lo = lo - 1;
                padded_buf.clear();
                padded_buf.push_str(std::str::from_utf8(&core[sub_lo..]).expect("utf8"));
                padded_buf.extend(std::iter::repeat('E').take(padding));
                (padded_buf.as_bytes(), padding + sub_lo, true)
            } else {
                return None;
            };

            let span_limit = if lo > 0 && hi < core.len() {
                cur_limit.min(max_edits)
            } else {
                cur_limit
            };
            let found = self.single_pass_endpoints_within_fast(sub, scratch, span_limit);
            let right_ok = !touches_right
                || !self.possible_padded_end(
                    scratch,
                    (self.length / 5)
                        .saturating_sub((self.length - padding).div_ceil(49))
                        .max(1),
                    (self.length - padding).div_ceil(49),
                );
            match found {
                None => {
                    if !right_ok {
                        return None;
                    }
                }
                Some((best, first, last)) if best <= max_edits => {
                    if best == best_dist {
                        return None;
                    }
                    if best < best_dist {
                        let mut aln = self.recover(sub, best, first, last, scratch);
                        aln.start += coord_offset;
                        aln.end += coord_offset;
                        best_dist = best;
                        best_aln = Some(aln);
                        cur_limit = cur_limit.min(best);
                    }
                }
                Some((best, first, last)) => {
                    if !right_ok {
                        return None;
                    }
                    let mut aln = self.recover(sub, best, first, last, scratch);
                    if aln.distance.saturating_sub(aln.terminal_insertions) <= max_edits {
                        if best == best_dist {
                            return None;
                        }
                        if best < best_dist {
                            aln.start += coord_offset;
                            aln.end += coord_offset;
                            best_dist = best;
                            best_aln = Some(aln);
                            cur_limit = cur_limit.min(best);
                        }
                    }
                }
            }
        }
        Some(best_aln)
    }

    #[inline(always)]
    fn single_pass_endpoints_within_fast(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        limit: usize,
    ) -> Option<(usize, usize, usize)> {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("bmi1")
            && std::arch::is_x86_feature_detected!("bmi2")
            && std::arch::is_x86_feature_detected!("popcnt")
        {
            return unsafe { self.single_pass_endpoints_within_bmi(target, scratch, limit) };
        }
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("popcnt") {
            return unsafe { self.single_pass_endpoints_within_popcnt(target, scratch, limit) };
        }
        self.single_pass_endpoints_within(target, scratch, limit)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "popcnt,bmi1,bmi2")]
    unsafe fn single_pass_endpoints_within_bmi(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        limit: usize,
    ) -> Option<(usize, usize, usize)> {
        self.single_pass_endpoints_within(target, scratch, limit)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "popcnt")]
    unsafe fn single_pass_endpoints_within_popcnt(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        limit: usize,
    ) -> Option<(usize, usize, usize)> {
        self.single_pass_endpoints_within(target, scratch, limit)
    }

    fn exact_match(&self, core: &[u8]) -> Option<RefindAlignment> {
        // A later exact match must also contain this prefix, even if
        // it extends into the wildcard padding. Keep the last-end tie.
        // Forward memmem::Finder uses AVX2 SIMD whereas FinderRev is scalar.
        let padding = self.length / 2;
        let prefix_len = self.length - padding;
        if core.len() < prefix_len {
            return None;
        }
        let needle_len = prefix_len.min(32);
        let finder = self.prefix_finder.get_or_init(|| {
            memchr::memmem::Finder::new(&self.query[..needle_len]).into_owned()
        });
        let search_end = core.len() - prefix_len + needle_len;
        let haystack = &core[..search_end];
        let mut last_hit = None;
        let mut pos = 0;
        while let Some(rel) = finder.find(&haystack[pos..]) {
            let index = pos + rel;
            let width = self.length.min(core.len() - index);
            if core[index..index + width] == self.query[..width] {
                last_hit = Some(index);
            }
            pos = index + 1;
        }
        last_hit.map(|index| RefindAlignment {
            distance: 0,
            start: padding + index,
            end: padding + index + self.length,
            terminal_insertions: 0,
        })
    }

    /// Only for unambiguous windows where a full exact hit passes.
    /// possible indicates whether each strand can still pass the active filter
    /// (e.g., from IdentityTiles::locate for HighIdentity).
    /// Exact match when we already know `core[known..known + self.length] == self.query`.
    /// Only scans `known + 1..` to preserve the last-end tie.
    fn exact_match_from(&self, core: &[u8], known: usize) -> RefindAlignment {
        let padding = self.length / 2;
        let prefix_len = self.length - padding;
        let needle_len = prefix_len.min(32);
        let search_end = core.len() - prefix_len + needle_len;
        let mut last_hit = known;
        let mut pos = known + 1;
        if pos < search_end {
            let finder = self.prefix_finder.get_or_init(|| {
                memchr::memmem::Finder::new(&self.query[..needle_len]).into_owned()
            });
            let haystack = &core[..search_end];
            while let Some(rel) = finder.find(&haystack[pos..]) {
                let index = pos + rel;
                let width = self.length.min(core.len() - index);
                if core[index..index + width] == self.query[..width] {
                    last_hit = index;
                }
                pos = index + 1;
            }
        }
        RefindAlignment {
            distance: 0,
            start: padding + last_hit,
            end: padding + last_hit + self.length,
            terminal_insertions: 0,
        }
    }

    /// Strand-ordered exact dominance check where strand 0 wins all score ties
    /// over strand 1 (matching search_prepared's strict '>' comparison).
    /// `anchor_rel` gives optional relative start offsets in cores[0] and cores[1]
    /// where an exact match is likely to occur.
    pub(crate) fn dominant_exact_ordered(
        &self,
        cores: [&[u8]; 2],
        possible: [bool; 2],
        filter: WindowFilter,
        anchor_rel: Option<[usize; 2]>,
    ) -> ExactCheck {
        let len = self.length;
        if let Some([rel0, rel1]) = anchor_rel {
            if possible[0] && rel0 + len <= cores[0].len() && &cores[0][rel0..rel0 + len] == &*self.query {
                let hit = self.exact_match_from(cores[0], rel0);
                if hit.end <= len / 2 + cores[0].len() {
                    return ExactCheck::Dominant([Some(hit), None]);
                }
            }
            if possible[1] && rel1 + len <= cores[1].len() && &cores[1][rel1..rel1 + len] == &*self.query {
                let hit = self.exact_match_from(cores[1], rel1);
                if hit.end <= len / 2 + cores[1].len()
                    && (!possible[0] || !self.can_tie_exact_zero_del_with(cores[0], filter))
                {
                    return ExactCheck::Dominant([None, Some(hit)]);
                }
            }
        }
        if possible[0] {
            if let Some(hit) = self.exact_match(cores[0]) {
                if hit.end <= len / 2 + cores[0].len() {
                    return ExactCheck::Dominant([Some(hit), None]);
                }
            }
        }
        let mut found = [None; 2];
        if possible[1] {
            if let Some(hit) = self.exact_match(cores[1]) {
                if hit.end <= len / 2 + cores[1].len()
                    && (!possible[0] || !self.can_tie_exact_zero_del_with(cores[0], filter))
                {
                    return ExactCheck::Dominant([None, Some(hit)]);
                }
                found[1] = Some(hit);
            }
        }
        ExactCheck::Partial(found)
    }

    pub(crate) fn local_distance_hint(
        &self,
        local_core: &[u8],
        scratch: &mut RefindScratch,
        filter: WindowFilter,
        limit_hint: usize,
    ) -> usize {
        let limit = self.window_limit(filter).min(limit_hint);
        if limit == 0 || local_core.is_empty() {
            return limit_hint;
        }
        self.single_pass_endpoints_within_fast(local_core, scratch, limit)
            .map_or(limit_hint, |(best, _, _)| best.min(limit_hint))
    }

    pub(crate) fn dominant_exact_with(
        &self,
        cores: [&[u8]; 2],
        possible: [bool; 2],
        filter: WindowFilter,
    ) -> ExactCheck {
        let mut found = [None; 2];
        for strand in 0..2 {
            if !possible[strand] {
                continue;
            }
            if let Some(hit) = self.exact_match(cores[strand]) {
                if hit.end <= self.length / 2 + cores[strand].len()
                    && (!possible[strand ^ 1]
                        || !self.can_tie_exact_zero_del_with(cores[strand ^ 1], filter))
                {
                    let mut result = [None; 2];
                    result[strand] = Some(hit);
                    return ExactCheck::Dominant(result);
                }
                found[strand] = Some(hit);
            }
        }
        ExactCheck::Partial(found)
    }

    #[allow(dead_code)]
    pub(crate) fn dominant_exact(&self, cores: [&[u8]; 2]) -> Option<[Option<RefindAlignment>; 2]> {
        match self.dominant_exact_with(cores, [true, true], WindowFilter::HighCoverage) {
            ExactCheck::Dominant(r) => Some(r),
            ExactCheck::Partial(_) => None,
        }
    }

    /// Exact tie check for unambiguous windows when one strand already has a
    /// full verbatim match (score = L). Because score = length - distance +
    /// terminal_insertions = M - (D_q - terminal_insertions) <= M <= L, any
    /// alignment on the opposite strand with score >= L (even under IEEE-754
    /// rounding) must match all L query bases with 0 deletions and 0
    /// substitutions (M == L, only target insertions allowed).
    fn can_tie_exact_zero_del_with(&self, core: &[u8], filter: WindowFilter) -> bool {
        let len = self.length;
        if core.len() < len {
            return false;
        }
        let limit = match filter {
            WindowFilter::HighIdentity => self.window_limit(WindowFilter::HighIdentity),
            _ => self.window_limit(WindowFilter::HighCoverage),
        };
        let span = len + limit;
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx512f")
            && std::arch::is_x86_feature_detected!("avx512bw")
            && std::arch::is_x86_feature_detected!("avx512vl")
        {
            return unsafe { Self::can_tie_exact_zero_del_avx512(&self.query, core, span) };
        }
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            return unsafe { Self::can_tie_exact_zero_del_avx2(&self.query, core, span) };
        }
        Self::can_tie_exact_zero_del_scalar(&self.query, core, span)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f,avx512bw,avx512vl")]
    unsafe fn can_tie_exact_zero_del_avx512(query: &[u8], core: &[u8], span: usize) -> bool {
        use std::arch::x86_64::*;
        let len = query.len();
        let step = len.max(1);
        let max_start = core.len().saturating_sub(len);
        let n_win = max_start / step + 1;
        let va = _mm512_set1_epi8(b'A' as i8);
        let vc = _mm512_set1_epi8(b'C' as i8);
        let vt = _mm512_set1_epi8(b'T' as i8);
        let vg = _mm512_set1_epi8(b'G' as i8);
        let qptr = query.as_ptr();
        let cptr = core.as_ptr();

        // Process 4 windows in parallel to break the serial tzcnt/query[p] dependency chain.
        let mut wi = 0usize;
        while wi + 4 <= n_win {
            let s0 = wi * step;
            let s1 = (wi + 1) * step;
            let s2 = (wi + 2) * step;
            let s3 = (wi + 3) * step;
            let e0 = core.len().min(s0 + step + span);
            let e1 = core.len().min(s1 + step + span);
            let e2 = core.len().min(s2 + step + span);
            let e3 = core.len().min(s3 + step + span);
            let mut off = [s0, s1, s2, s3];
            let ends = [e0, e1, e2, e3];
            let mut p = [0usize; 4];
            let mut active = 0u8;
            for k in 0..4 {
                if ends[k] - off[k] >= len {
                    active |= 1 << k;
                }
            }
            while active == 0xF
                && off[0] + 64 <= ends[0]
                && off[1] + 64 <= ends[1]
                && off[2] + 64 <= ends[2]
                && off[3] + 64 <= ends[3]
            {
                let v0 = _mm512_loadu_si512(cptr.add(off[0]) as *const __m512i);
                let v1 = _mm512_loadu_si512(cptr.add(off[1]) as *const __m512i);
                let v2 = _mm512_loadu_si512(cptr.add(off[2]) as *const __m512i);
                let v3 = _mm512_loadu_si512(cptr.add(off[3]) as *const __m512i);
                let m0 = [
                    _mm512_cmpeq_epi8_mask(v0, va),
                    _mm512_cmpeq_epi8_mask(v0, vc),
                    _mm512_cmpeq_epi8_mask(v0, vt),
                    _mm512_cmpeq_epi8_mask(v0, vg),
                ];
                let m1 = [
                    _mm512_cmpeq_epi8_mask(v1, va),
                    _mm512_cmpeq_epi8_mask(v1, vc),
                    _mm512_cmpeq_epi8_mask(v1, vt),
                    _mm512_cmpeq_epi8_mask(v1, vg),
                ];
                let m2 = [
                    _mm512_cmpeq_epi8_mask(v2, va),
                    _mm512_cmpeq_epi8_mask(v2, vc),
                    _mm512_cmpeq_epi8_mask(v2, vt),
                    _mm512_cmpeq_epi8_mask(v2, vg),
                ];
                let m3 = [
                    _mm512_cmpeq_epi8_mask(v3, va),
                    _mm512_cmpeq_epi8_mask(v3, vc),
                    _mm512_cmpeq_epi8_mask(v3, vt),
                    _mm512_cmpeq_epi8_mask(v3, vg),
                ];
                let mut pos0 = 0u32;
                let mut pos1 = 0u32;
                let mut pos2 = 0u32;
                let mut pos3 = 0u32;
                let mut p0 = p[0];
                let mut p1 = p[1];
                let mut p2 = p[2];
                let mut p3 = p[3];
                loop {
                    let mut any = false;
                    if pos0 < 64 {
                        let c = ((*qptr.add(p0) & 6) >> 1) as usize;
                        let m = *m0.get_unchecked(c) >> pos0;
                        if m != 0 {
                            pos0 += m.trailing_zeros() + 1;
                            p0 += 1;
                            if p0 == len { return true; }
                            any = true;
                        } else {
                            pos0 = 64;
                        }
                    }
                    if pos1 < 64 {
                        let c = ((*qptr.add(p1) & 6) >> 1) as usize;
                        let m = *m1.get_unchecked(c) >> pos1;
                        if m != 0 {
                            pos1 += m.trailing_zeros() + 1;
                            p1 += 1;
                            if p1 == len { return true; }
                            any = true;
                        } else {
                            pos1 = 64;
                        }
                    }
                    if pos2 < 64 {
                        let c = ((*qptr.add(p2) & 6) >> 1) as usize;
                        let m = *m2.get_unchecked(c) >> pos2;
                        if m != 0 {
                            pos2 += m.trailing_zeros() + 1;
                            p2 += 1;
                            if p2 == len { return true; }
                            any = true;
                        } else {
                            pos2 = 64;
                        }
                    }
                    if pos3 < 64 {
                        let c = ((*qptr.add(p3) & 6) >> 1) as usize;
                        let m = *m3.get_unchecked(c) >> pos3;
                        if m != 0 {
                            pos3 += m.trailing_zeros() + 1;
                            p3 += 1;
                            if p3 == len { return true; }
                            any = true;
                        } else {
                            pos3 = 64;
                        }
                    }
                    if !any {
                        break;
                    }
                }
                p = [p0, p1, p2, p3];
                for k in 0..4 {
                    off[k] += 64;
                    if p[k] + (ends[k] - off[k]) < len {
                        active &= !(1 << k);
                    }
                }
            }
            for k in 0..4 {
                if (active & (1 << k)) == 0 {
                    continue;
                }
                let mut pk = p[k];
                let mut ok = off[k];
                let ek = ends[k];
                while ok + 64 <= ek && pk + (ek - ok) >= len {
                    let v = _mm512_loadu_si512(cptr.add(ok) as *const __m512i);
                    let masks = [
                        _mm512_cmpeq_epi8_mask(v, va),
                        _mm512_cmpeq_epi8_mask(v, vc),
                        _mm512_cmpeq_epi8_mask(v, vt),
                        _mm512_cmpeq_epi8_mask(v, vg),
                    ];
                    let mut pos = 0u32;
                    while pos < 64 {
                        let c = ((*qptr.add(pk) & 6) >> 1) as usize;
                        let m = *masks.get_unchecked(c) >> pos;
                        if m == 0 {
                            break;
                        }
                        pos += m.trailing_zeros() + 1;
                        pk += 1;
                        if pk == len {
                            return true;
                        }
                    }
                    ok += 64;
                }
                while ok < ek && pk + (ek - ok) >= len {
                    pk += usize::from(*cptr.add(ok) == *qptr.add(pk));
                    if pk == len {
                        return true;
                    }
                    ok += 1;
                }
            }
            wi += 4;
        }
        while wi < n_win {
            let mut ok = wi * step;
            let ek = core.len().min(ok + step + span);
            let mut pk = 0usize;
            while ok + 64 <= ek && pk + (ek - ok) >= len {
                let v = _mm512_loadu_si512(cptr.add(ok) as *const __m512i);
                let masks = [
                    _mm512_cmpeq_epi8_mask(v, va),
                    _mm512_cmpeq_epi8_mask(v, vc),
                    _mm512_cmpeq_epi8_mask(v, vt),
                    _mm512_cmpeq_epi8_mask(v, vg),
                ];
                let mut pos = 0u32;
                while pos < 64 {
                    let c = ((*qptr.add(pk) & 6) >> 1) as usize;
                    let m = *masks.get_unchecked(c) >> pos;
                    if m == 0 {
                        break;
                    }
                    pos += m.trailing_zeros() + 1;
                    pk += 1;
                    if pk == len {
                        return true;
                    }
                }
                ok += 64;
            }
            while ok < ek && pk + (ek - ok) >= len {
                pk += usize::from(*cptr.add(ok) == *qptr.add(pk));
                if pk == len {
                    return true;
                }
                ok += 1;
            }
            wi += 1;
        }
        false
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn can_tie_exact_zero_del_avx2(query: &[u8], core: &[u8], span: usize) -> bool {
        use std::arch::x86_64::*;
        let len = query.len();
        let step = len.max(1);
        let va = _mm256_set1_epi8(b'A' as i8);
        let vc = _mm256_set1_epi8(b'C' as i8);
        let vt = _mm256_set1_epi8(b'T' as i8);
        let vg = _mm256_set1_epi8(b'G' as i8);
        for start in (0..=core.len().saturating_sub(len)).step_by(step) {
            let window = &core[start..core.len().min(start + step + span)];
            let mut p = 0usize;
            let mut rem = window.len();
            let mut chunks = window.chunks_exact(32);
            for chunk in &mut chunks {
                if p + rem < len {
                    break;
                }
                let v = _mm256_loadu_si256(chunk.as_ptr() as *const __m256i);
                // (b & 6) >> 1 maps A->0, C->1, T->2, G->3.
                let masks = [
                    _mm256_movemask_epi8(_mm256_cmpeq_epi8(v, va)) as u32,
                    _mm256_movemask_epi8(_mm256_cmpeq_epi8(v, vc)) as u32,
                    _mm256_movemask_epi8(_mm256_cmpeq_epi8(v, vt)) as u32,
                    _mm256_movemask_epi8(_mm256_cmpeq_epi8(v, vg)) as u32,
                ];
                let mut pos = 0u32;
                while pos < 32 {
                    let code = ((*query.get_unchecked(p) & 6) >> 1) as usize;
                    let m = *masks.get_unchecked(code) >> pos;
                    if m == 0 {
                        break;
                    }
                    pos += m.trailing_zeros() + 1;
                    p += 1;
                    if p == len {
                        return true;
                    }
                }
                rem -= 32;
            }
            if p + rem >= len {
                for &b in chunks.remainder() {
                    if p + rem < len {
                        break;
                    }
                    rem -= 1;
                    p += usize::from(b == query[p]);
                    if p == len {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn can_tie_exact_zero_del_scalar(query: &[u8], core: &[u8], span: usize) -> bool {
        let len = query.len();
        let step = len.max(1);
        for start in (0..=core.len().saturating_sub(len)).step_by(step) {
            let window = &core[start..core.len().min(start + step + span)];
            let mut p = 0usize;
            let mut rem = window.len();
            for &b in window {
                if p + rem < len {
                    break;
                }
                rem -= 1;
                p += usize::from(b == query[p]);
                if p == len {
                    return true;
                }
            }
        }
        false
    }

    #[cfg(test)]
    fn can_tie_exact(&self, core: &[u8]) -> bool {
        const MAX_TAIL: usize = 16;
        let len = self.length;
        let tail = self.unmatched_tail.expect("unambiguous query");
        if tail > MAX_TAIL {
            return true;
        }
        let span = len + self.window_limit(WindowFilter::HighCoverage);
        let quads = self.quads.get_or_init(|| {
            let mut v = Vec::with_capacity(self.query.len());
            v.extend(self.query.windows(4).map(quad));
            v.into_boxed_slice()
        });
        let step = len.max(1);
        let qlen = quads.len();
        for start in (0..=core.len().saturating_sub(len)).step_by(step) {
            let window = &core[start..core.len().min(start + step + span)];
            let mut prefixes = [0usize; MAX_TAIL + 1];
            let prefixes = &mut prefixes[..=tail];
            for (i, prefix) in prefixes.iter_mut().enumerate() {
                *prefix = i;
            }
            let chunks = window.chunks_exact(4);
            let mut rem_bytes = chunks.len() * 4 + 3;
            for chunk in chunks {
                if prefixes[tail] + rem_bytes < len {
                    break;
                }
                rem_bytes -= 4;
                let advance = &QUAD_ADVANCE[usize::from(quad(chunk))];
                let mut skipped = 0;
                for prefix in &mut *prefixes {
                    let old = *prefix;
                    let q = if old < qlen { quads[old] } else { 0 };
                    *prefix = skipped.max(old + usize::from(advance[usize::from(q)]));
                    skipped = old + 5;
                }
                if prefixes[tail] + 3 >= len {
                    return true;
                }
            }
        }
        false
    }

    #[cfg(test)]
    pub fn align(&self, target: &[u8]) -> Option<RefindAlignment> {
        self.align_with_scratch(target, &mut RefindScratch::default())
    }

    #[cfg(test)]
    fn align_with_scratch(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
    ) -> Option<RefindAlignment> {
        self.align_window(target, scratch, WindowFilter::Full)
    }

    pub(crate) fn align_window(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        filter: WindowFilter,
    ) -> Option<RefindAlignment> {
        self.align_window_opt(target, scratch, filter, false)
    }

    pub(crate) fn align_window_opt(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        filter: WindowFilter,
        skip_exact: bool,
    ) -> Option<RefindAlignment> {
        self.align_window_hint(target, scratch, filter, skip_exact, usize::MAX)
    }

    pub(crate) fn align_window_hint(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        filter: WindowFilter,
        skip_exact: bool,
        limit_hint: usize,
    ) -> Option<RefindAlignment> {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("bmi1")
            && std::arch::is_x86_feature_detected!("bmi2")
            && std::arch::is_x86_feature_detected!("popcnt")
        {
            return unsafe { self.align_with_bmi(target, scratch, filter, skip_exact, limit_hint) };
        }
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("popcnt") {
            return unsafe { self.align_with_popcnt(target, scratch, filter, skip_exact, limit_hint) };
        }
        self.align_inner(target, scratch, filter, skip_exact, limit_hint)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "popcnt,bmi1,bmi2")]
    unsafe fn align_with_bmi(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        filter: WindowFilter,
        skip_exact: bool,
        limit_hint: usize,
    ) -> Option<RefindAlignment> {
        self.align_inner(target, scratch, filter, skip_exact, limit_hint)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "popcnt")]
    unsafe fn align_with_popcnt(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        filter: WindowFilter,
        skip_exact: bool,
        limit_hint: usize,
    ) -> Option<RefindAlignment> {
        self.align_inner(target, scratch, filter, skip_exact, limit_hint)
    }

    #[inline(always)]
    fn align_inner(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        filter: WindowFilter,
        skip_exact: bool,
        limit_hint: usize,
    ) -> Option<RefindAlignment> {
        if target.is_empty() {
            return None;
        }
        if filter != WindowFilter::Full {
            let padding = self.length / 2;
            if !skip_exact {
                let core = &target[padding..target.len() - padding];
                if let Some(hit) = self.exact_match(core) {
                    return Some(hit);
                }
            }
            let limit = self.window_limit(filter).min(limit_hint);
            if let Some((best, first, last)) =
                self.single_pass_endpoints_within(target, scratch, limit)
            {
                return Some(self.recover(target, best, first, last, scratch));
            }
            // At the last column, real bases <= length - padding + edits.
            // At 80% identity this cannot cover 70% of the query. At 98%,
            // test the last unpadded column before falling back to full DP.
            if filter == WindowFilter::HighCoverage {
                return None;
            }
            let (min_row, edits) = match filter {
                WindowFilter::HighIdentity => {
                    let e = (self.length - padding).div_ceil(49);
                    ((self.length / 5).saturating_sub(e).max(1), e)
                }
                WindowFilter::Identity80 => {
                    let e = (self.length - padding).div_ceil(4);
                    (1, e)
                }
                _ => unreachable!(),
            };
            if !self.possible_padded_end(scratch, min_row, edits) {
                return None;
            }
        }
        let (best, first_end, last_end) = self.single_pass_endpoints(target, scratch)?;
        Some(self.recover(target, best, first_end, last_end, scratch))
    }

    // Remove the trailing insertions, then strip the matching E suffix
    // diagonally. The remaining query prefix must cover >20% real bases
    // (minus at most `edits` gaps) at the last unpadded column. The bounded
    // scan leaves exactly that column in scratch; pruned rows exceed `edits`.
    fn possible_padded_end(&self, scratch: &RefindScratch, min_row: usize, edits: usize) -> bool {
        for (block, state) in scratch.states.iter().enumerate().skip((min_row - 1) / 64) {
            let bottom = ((block + 1) * 64).min(self.length);
            let mut distance = state.distance;
            for row in ((block * 64 + 1).max(min_row)..=bottom).rev() {
                if distance <= edits {
                    return true;
                }
                let shift = (row - 1) % 64;
                distance += ((state.negative >> shift) & 1) as usize;
                distance -= ((state.positive >> shift) & 1) as usize;
            }
        }
        false
    }

    /// A cheap first distance limit: zero when the query occurs verbatim in
    /// the target, since that occurrence is a zero-cost global alignment.
    fn first_limit(&self, target: &[u8]) -> Option<usize> {
        // Only worth it when the limit can prune whole 64-row blocks.
        if self.length <= 64 {
            return None;
        }
        self.query_finder
            .get_or_init(|| memchr::memmem::Finder::new(&self.query).into_owned())
            .find(target)
            .map(|_| 0)
    }

    #[inline(always)]
    fn single_pass_endpoints(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
    ) -> Option<(usize, usize, usize)> {
        // Every cell of the last row is at most the query length, so an
        // unlimited scan always finds an endpoint for a nonempty target. A
        // scan limited to `limit` is exact whenever it finds an endpoint: the
        // block cut-off only discards cells whose distance exceeds the bound,
        // and the bound never drops below the optimum. If the limited scan
        // finds nothing, the optimum exceeds `limit` and the full scan runs
        // (the verbatim-occurrence limit of zero always succeeds).
        if let Some(limit) = self.first_limit(target) {
            if let Some(found) = self.single_pass_endpoints_within(target, scratch, limit) {
                return Some(found);
            }
        }
        self.single_pass_endpoints_within(target, scratch, self.length)
    }

    #[inline(always)]
    fn single_pass_endpoints_within(
        &self,
        target: &[u8],
        scratch: &mut RefindScratch,
        limit: usize,
    ) -> Option<(usize, usize, usize)> {
        let pattern = self
            .forward
            .get_or_init(|| GlobalPattern::new(self.query.iter().copied()));
        let mut bound = limit.min(self.length);
        let mut first = 0;
        let mut last = 0;
        let (prefix, core_end) = if self.matches_padding {
            let prefix = target.iter().take_while(|&&base| base == b'E').count();
            let suffix = target[prefix..]
                .iter()
                .rev()
                .take_while(|&&base| base == b'E')
                .count();
            (prefix, target.len() - suffix)
        } else {
            (0, target.len())
        };
        pattern.reset_after_padding(&mut scratch.states, prefix, false);
        let states = &mut scratch.states;
        let blocks = states.len();
        let mut active = blocks;
        if prefix != 0 {
            let distance = self.length.saturating_sub(prefix);
            if distance <= bound {
                bound = distance;
                first = self.length.min(prefix);
                last = prefix;
            }
        }
        if blocks == 1 {
            let mut pos = states[0].positive;
            let mut neg = states[0].negative;
            let mut dist = states[0].distance;
            let shift = pattern.last_shift;
            for (core_index, &base) in target[prefix..core_end].iter().enumerate() {
                let equal = pattern.masks[usize::from(pattern.slots[usize::from(base)])];
                let xv = equal | neg;
                let xh = ((equal & pos).wrapping_add(pos) ^ pos) | equal;
                let ph = neg | !(xh | pos);
                let mh = pos & xh;
                dist = dist.wrapping_add(((ph >> shift) & 1) as usize);
                dist = dist.wrapping_sub(((mh >> shift) & 1) as usize);
                let ph = ph << 1;
                let mh = mh << 1;
                pos = mh | !(xv | ph);
                neg = ph & xv;
                if dist <= bound {
                    let end = prefix + core_index + 1;
                    if first == 0 || dist < bound {
                        first = end;
                    }
                    last = end;
                    bound = dist;
                }
            }
            states[0] = GlobalState {
                positive: pos,
                negative: neg,
                distance: dist,
            };
        } else {
            let core_slice = &target[prefix..core_end];
            let mut core_index = 0usize;
            while core_index < core_slice.len() {
                if active == 1 {
                    let mut pos = states[0].positive;
                    let mut neg = states[0].negative;
                    let mut dist = states[0].distance;
                    while core_index < core_slice.len() {
                        let base = unsafe { *core_slice.get_unchecked(core_index) };
                        let offset = usize::from(pattern.slots[usize::from(base)]) * blocks;
                        let equal = unsafe { *pattern.masks.get_unchecked(offset) };
                        let xv = equal | neg;
                        let xh = ((equal & pos).wrapping_add(pos) ^ pos) | equal;
                        let ph = neg | !(xh | pos);
                        let mh = pos & xh;
                        let pos_out = ph >> 63;
                        let neg_out = mh >> 63;
                        let prev_dist = dist;
                        dist = dist.wrapping_add(pos_out as usize).wrapping_sub(neg_out as usize);
                        let ph = ph << 1;
                        let mh = mh << 1;
                        pos = mh | !(xv | ph);
                        neg = ph & xv;
                        if prev_dist <= bound {
                            let eq1 = unsafe { *pattern.masks.get_unchecked(offset + 1) };
                            let carry = pos_out as i8 - neg_out as i8;
                            if eq1 & 1 != 0 || carry < 0 {
                                states[0] = GlobalState { positive: pos, negative: neg, distance: dist };
                                let width = (self.length - 64).min(64);
                                states[1] = GlobalState {
                                    positive: u64::MAX,
                                    negative: 0,
                                    distance: prev_dist + width,
                                };
                                advance_refind_block(
                                    &mut states[1],
                                    eq1,
                                    pattern.boundary(1),
                                    carry,
                                );
                                active = 2;
                                if active == blocks {
                                    let distance = states[blocks - 1].distance;
                                    if distance <= bound {
                                        let end = prefix + core_index + 1;
                                        if first == 0 || distance < bound {
                                            first = end;
                                        }
                                        last = end;
                                        bound = distance;
                                    }
                                }
                                let state = &states[1];
                                let used = pattern.used(1);
                                if state.distance > bound
                                    && (state.distance >= bound + 64
                                        || state.distance.saturating_sub((state.positive & used).count_ones() as usize) > bound)
                                {
                                    active = 1;
                                    core_index += 1;
                                    continue;
                                }
                                core_index += 1;
                                break;
                            }
                        }
                        core_index += 1;
                    }
                    if active == 1 {
                        states[0] = GlobalState { positive: pos, negative: neg, distance: dist };
                    }
                    continue;
                }
                let base = unsafe { *core_slice.get_unchecked(core_index) };
                let index = prefix + core_index;
                let offset = usize::from(pattern.slots[usize::from(base)]) * blocks;
                let equalities = &pattern.masks[offset..offset + blocks];
                let (mut positive_carry, mut negative_carry) = (0, 0);
                let full = active.min(blocks - 1);
                for (state, &equal) in states[..full].iter_mut().zip(equalities) {
                    (positive_carry, negative_carry) =
                        advance_block_bits(state, equal, 63, positive_carry, negative_carry);
                }
                if active == blocks {
                    (positive_carry, negative_carry) = advance_block_bits(
                        &mut states[full],
                        equalities[full],
                        pattern.last_shift,
                        positive_carry,
                        negative_carry,
                    );
                }
                let carry = positive_carry as i8 - negative_carry as i8;
                if active < blocks
                    && states[active - 1]
                        .distance
                        .wrapping_add_signed(-isize::from(carry))
                        <= bound
                    && (equalities[active] & 1 != 0 || carry < 0)
                {
                    let width = (self.length - active * 64).min(64);
                    states[active] = GlobalState {
                        positive: u64::MAX,
                        negative: 0,
                        distance: (states[active - 1].distance + width)
                            .wrapping_add_signed(-isize::from(carry)),
                    };
                    advance_refind_block(
                        &mut states[active],
                        equalities[active],
                        pattern.boundary(active),
                        carry,
                    );
                    active += 1;
                }
                if active == blocks {
                    let distance = states[blocks - 1].distance;
                    if distance <= bound {
                        if first == 0 || distance < bound {
                            first = index + 1;
                        }
                        last = index + 1;
                        bound = distance;
                    }
                }
                while active > 1 && {
                    let state = &states[active - 1];
                    let used = pattern.used(active - 1);
                    state.distance > bound
                        && (state.distance >= bound + 64
                            || state
                                .distance
                                .saturating_sub((state.positive & used).count_ones() as usize)
                                > bound)
                } {
                    active -= 1;
                }
                core_index += 1;
            }
        }
        // An all-matching column copies the previous column one row down:
        // its zero-cost diagonal cannot lose to either unit-cost gap. Read
        // only active rows (all discarded rows exceeded the bound).
        let suffix = target.len() - core_end;
        if suffix != 0 {
            let low = self.length.saturating_sub(suffix).max(1);
            let high = (self.length - 1).min(active * 64);
            if low <= high {
                for block in ((low - 1) / 64..=(high - 1) / 64).rev() {
                    let state = states[block];
                    let bottom = ((block + 1) * 64).min(self.length);
                    let mut distance = state.distance;
                    for row in ((block * 64 + 1).max(low)..=bottom).rev() {
                        if row <= high && distance <= bound {
                            let end = core_end + (self.length - row);
                            if first == 0 || distance < bound {
                                first = end;
                            }
                            last = end;
                            bound = distance;
                        }
                        let shift = (row - 1) % 64;
                        distance += ((state.negative >> shift) & 1) as usize;
                        distance -= ((state.positive >> shift) & 1) as usize;
                    }
                }
            }
            if suffix >= self.length {
                if first == 0 || bound != 0 {
                    first = core_end + self.length;
                }
                last = target.len();
                bound = 0;
            }
        }
        states.truncate(active);
        (first != 0).then_some((bound, first, last))
    }

    #[inline(always)]
    fn recover(
        &self,
        target: &[u8],
        best: usize,
        first_end: usize,
        last_end: usize,
        scratch: &mut RefindScratch,
    ) -> RefindAlignment {
        if best == 0 {
            return RefindAlignment {
                distance: 0,
                start: last_end - self.length,
                end: last_end,
                terminal_insertions: 0,
            };
        }
        // Bit-parallel recover() already bands to active 64-bit blocks and
        // short-circuits interior unique endpoints without a forward pass.
        let forward = self
            .forward
            .get_or_init(|| GlobalPattern::new(self.query.iter().copied()));
        let reverse = self
            .reverse
            .get_or_init(|| GlobalPattern::new(self.query.iter().rev().copied()));
        let find_start = |end: usize, scratch: &mut RefindScratch| {
            let max_width = end.min(self.length.saturating_add(best));
            let padding = if self.matches_padding {
                target[end - max_width..end]
                    .iter()
                    .rev()
                    .take_while(|&&b| b == b'E')
                    .count()
            } else {
                0
            };
            reverse.reset_after_padding(&mut scratch.states, padding, true);
            let blocks = reverse.blocks;
            // Only cells within `best` of the diagonal can be at or below
            // `best` (a cell is at least |i - j|), and only those decide
            // whether the last row equals `best`. Blocks entirely below that
            // band are started late from the upper-bound column `above + k`,
            // and blocks entirely above it are dropped with the top-row carry
            // of +1 per column fed to the next block. Both keep every cell an
            // upper bound on its true value, exact whenever the true value is
            // at most `best` (an optimal path never passes a larger cell), so
            // the columns where the last row equals `best` are unchanged.
            let mut low = 0;
            let mut high = blocks.min((padding + best + 1) / 64 + 1);
            let mut start = None;
            for width in [self.length - best, self.length + best] {
                if width != 0 && width <= padding {
                    start = Some(end - width);
                }
            }
            for j in padding + 1..=max_width {
                while high < blocks && 64 * high < j + best {
                    let width = (self.length - high * 64).min(64);
                    scratch.states[high] = GlobalState {
                        positive: u64::MAX,
                        negative: 0,
                        distance: scratch.states[high - 1].distance + width,
                    };
                    high += 1;
                }
                while low + 1 < high && j > 64 * (low + 1) + best {
                    low += 1;
                }
                let distance =
                    reverse.advance_range(&mut scratch.states, target[end - j], low, high);
                if high == blocks && distance == best {
                    start = Some(end - j);
                }
            }
            start.expect("Optimal alignment has a start")
        };
        let start = find_start(last_end, scratch);
        let first_start = if first_end == last_end {
            start
        } else {
            find_start(first_end, scratch)
        };
        // An insertion at an interior start could consume the preceding byte
        // instead, contradicting earliest optimal start. At a unique interior
        // endpoint a trailing insertion could similarly extend the endpoint.
        if first_start > 0 && first_end == last_end && last_end < target.len() {
            return RefindAlignment {
                distance: best,
                start,
                end: last_end,
                terminal_insertions: 0,
            };
        }
        let first_target = &target[first_start..first_end];
        let width = first_target.len();
        forward.reset(&mut scratch.states);
        // The traceback only visits cells at or below `best` and their
        // immediate neighbours, so only blocks inside `low..high` need to be
        // stored per column: blocks `>= high` decode directly to `row`, and
        // dropped blocks `< low` are never read.
        let blocks = forward.blocks;
        let max_band_blocks = blocks.min(best.saturating_mul(2).saturating_add(4) / 64 + 3);
        scratch.columns.clear();
        scratch.col_bands.clear();
        if first_start == 0 {
            scratch.columns.reserve(width * max_band_blocks);
            scratch.col_bands.reserve(width);
        }
        let mut low = 0;
        let mut high = blocks.min(best.saturating_add(3) / 64 + 1);
        for (column, &base) in first_target.iter().enumerate() {
            let j = column + 1;
            while high < blocks && 64 * high < j + best + 2 {
                let width = (self.length - high * 64).min(64);
                scratch.states[high] = GlobalState {
                    positive: u64::MAX,
                    negative: 0,
                    distance: scratch.states[high - 1].distance + width,
                };
                high += 1;
            }
            while low + 1 < high && j > 64 * (low + 1) + best + 2 {
                low += 1;
            }
            forward.advance_range(&mut scratch.states, base, low, high);
            if first_start == 0 {
                scratch.col_bands.push(ColumnBand {
                    offset: scratch.columns.len(),
                    low: low as u32,
                    high: high as u32,
                });
                scratch
                    .columns
                    .extend_from_slice(&scratch.states[low..high]);
            }
        }
        if first_start > 0 {
            // Only trailing insertions can remain. Insertion wins traceback
            // ties, so these are the final column's consecutive +1 deltas.
            let trailing = (0..self.length)
                .rev()
                .take(best)
                .take_while(|&i| scratch.states[i / 64].positive & (1u64 << (i % 64)) != 0)
                .count();
            return RefindAlignment {
                distance: best,
                start,
                end: last_end,
                terminal_insertions: trailing,
            };
        }
        let (mut i, mut j) = (self.length, width);
        let mut trailing = 0;
        let mut leading = 0;
        let mut at_end = true;
        while i > 0 || j > 0 {
            let distance = scratch.distance(forward, i, j);
            if i > 0 && (j == 0 || distance == scratch.distance(forward, i - 1, j) + 1) {
                if at_end {
                    trailing += 1;
                }
                leading += 1;
                i -= 1;
            } else {
                at_end = false;
                leading = 0;
                if i == 0 || distance == scratch.distance(forward, i, j - 1) + 1 {
                    j -= 1;
                } else {
                    i -= 1;
                    j -= 1;
                }
            }
        }
        scratch.release_oversized_columns();
        RefindAlignment {
            distance: best,
            start,
            end: last_end,
            terminal_insertions: trailing + leading,
        }
    }

    #[allow(dead_code)]
    fn recover_banded(
        &self,
        target: &[u8],
        best: usize,
        first_end: usize,
        last_end: usize,
        scratch: &mut RefindScratch,
    ) -> RefindAlignment {
        let query = &self.query;
        let cap = best + 1;
        let find_start = |end: usize, scratch: &mut RefindScratch| {
            scratch.previous.clear();
            scratch
                .previous
                .extend((0..=self.length).map(|i| i.min(cap)));
            scratch.current.resize(self.length + 1, cap);
            scratch.current.fill(cap);
            let mut start = None;
            for j in 1..=end.min(self.length.saturating_add(best)) {
                scratch.current[0] = j.min(cap);
                let first = j.saturating_sub(best).max(1);
                let last = j.saturating_add(best).min(self.length);
                if first > 1 {
                    scratch.current[first - 1] = cap;
                }
                if last < self.length {
                    scratch.current[last + 1] = cap;
                }
                for i in first..=last {
                    let diagonal = scratch.previous[i - 1]
                        + usize::from(!refind_equal(query[self.length - i], target[end - j]));
                    scratch.current[i] = diagonal
                        .min(scratch.previous[i] + 1)
                        .min(scratch.current[i - 1] + 1)
                        .min(cap);
                }
                if scratch.current[self.length] == best {
                    start = Some(end - j);
                }
                std::mem::swap(&mut scratch.previous, &mut scratch.current);
            }
            start.expect("Optimal alignment has a start")
        };
        let start = find_start(last_end, scratch);
        let first_start = if first_end == last_end {
            start
        } else {
            find_start(first_end, scratch)
        };
        let first_target = &target[first_start..first_end];
        let width = first_target.len();
        scratch.previous.clear();
        scratch.previous.extend((0..=width).map(|j| j.min(cap)));
        scratch.current.resize(width + 1, cap);
        scratch.current.fill(cap);
        scratch.paths.clear();
        scratch.row_offsets.resize(self.length + 1, 0);
        scratch.row_starts.resize(self.length + 1, 0);
        for i in 1..=self.length {
            scratch.current[0] = i.min(cap);
            let first = i.saturating_sub(best).max(1);
            let last = i.saturating_add(best).min(width);
            if first > 1 && first - 1 <= width {
                scratch.current[first - 1] = cap;
            }
            if last < width {
                scratch.current[last + 1] = cap;
            }
            scratch.row_offsets[i] = scratch.paths.len();
            scratch.row_starts[i] = first;
            for j in first..=last {
                let insertion = scratch.previous[j] + 1;
                let deletion = scratch.current[j - 1] + 1;
                let diagonal = scratch.previous[j - 1]
                    + usize::from(!refind_equal(query[i - 1], first_target[j - 1]));
                scratch.current[j] = insertion.min(deletion).min(diagonal).min(cap);
                scratch.paths.push(if scratch.current[j] == insertion {
                    1
                } else if scratch.current[j] == deletion {
                    2
                } else {
                    0
                });
            }
            std::mem::swap(&mut scratch.previous, &mut scratch.current);
        }
        let (mut i, mut j) = (self.length, width);
        let mut trailing = 0;
        let mut leading = 0;
        let mut at_end = true;
        while i > 0 || j > 0 {
            let op = if i == 0 {
                2
            } else if j == 0 {
                1
            } else {
                scratch.paths[scratch.row_offsets[i] + j - scratch.row_starts[i]]
            };
            if op == 1 {
                if at_end {
                    trailing += 1;
                }
                leading += 1;
                i -= 1;
            } else {
                at_end = false;
                leading = 0;
                if op == 0 {
                    i -= 1;
                }
                j -= 1;
            }
        }
        scratch.release_oversized_paths();
        RefindAlignment {
            distance: best,
            start,
            end: last_end,
            terminal_insertions: trailing + leading,
        }
    }
}

#[derive(Default)]
pub struct HwEditScratch {
    previous: Vec<usize>,
    current: Vec<usize>,
}

impl HwEditScratch {
    /// Compute the exact HW edit distance using reusable linear working memory.
    pub fn distance(&mut self, query: &[u8], target: &[u8]) -> usize {
        self.distance_with_limit(query, target, usize::MAX)
            .unwrap_or(usize::MAX)
    }

    /// Return the exact distance when it is within the limit, otherwise `None`.
    pub fn distance_with_limit(
        &mut self,
        query: &[u8],
        target: &[u8],
        max_distance: usize,
    ) -> Option<usize> {
        let m = query.len();
        let n = target.len();
        if m == 0 || n == 0 {
            return None;
        }

        if m <= n && target.windows(m).any(|window| window == query) {
            return Some(0);
        }

        let cap = max_distance.saturating_add(1);
        self.previous.resize(n + 1, 0);
        self.current.resize(n + 1, 0);
        self.previous.fill(0);

        for i in 1..=m {
            self.current[0] = i.min(cap);
            for j in 1..=n {
                let substitution = self.previous[j - 1]
                    .saturating_add(usize::from(query[i - 1] != target[j - 1]))
                    .min(cap);
                self.current[j] = substitution
                    .min(self.previous[j].saturating_add(1).min(cap))
                    .min(self.current[j - 1].saturating_add(1).min(cap));
            }
            std::mem::swap(&mut self.previous, &mut self.current);
            let row_minimum = self.previous.iter().copied().min().unwrap_or(cap);
            if row_minimum > max_distance {
                return None;
            }
        }

        let distance = self.previous[1..].iter().copied().min().unwrap_or(cap);
        (distance <= max_distance).then_some(distance)
    }
}

/// Compute the exact HW edit distance using linear working memory.
pub fn hw_edit_distance(query: &[u8], target: &[u8]) -> usize {
    HwEditScratch::default().distance(query, target)
}

/// Edlib-style alignment with HW (prefix-suffix free) mode
pub fn align_sequences(query: &[u8], target: &[u8], max_distance: usize) -> AlignmentResult {
    let m = query.len();
    let n = target.len();
    let no_match = AlignmentResult {
        edit_distance: usize::MAX,
        locations: vec![],
        alignment: None,
    };
    if m == 0 || n == 0 {
        return no_match;
    }

    let matcher = Myers::<u64>::new(query);
    let mut best_dist = usize::MAX;
    let mut best_end = 0;
    for (end, distance) in matcher.find_all_end(target, max_distance.min(m)) {
        if distance < best_dist {
            best_dist = distance;
            best_end = end + 1;
            if distance == 0 {
                break;
            }
        }
    }
    if best_dist == usize::MAX {
        return no_match;
    }
    if best_dist == 0 {
        return AlignmentResult {
            edit_distance: 0,
            locations: vec![(best_end - m, best_end)],
            alignment: None,
        };
    }

    // An optimal path consumes at most m + distance target bases. Propagate its
    // origin in that window, retaining the old substitution/deletion/insertion ties.
    let offset = best_end.saturating_sub(m.saturating_add(best_dist));
    let window = &target[offset..best_end];
    let width = window.len();
    let mut previous = vec![0; width + 1];
    let mut current = vec![0; width + 1];
    let mut previous_start: Vec<usize> = (0..=width).collect();
    let mut current_start = vec![0; width + 1];
    for i in 1..=m {
        current[0] = i;
        current_start[0] = 0;
        for j in 1..=width {
            let substitution = previous[j - 1] + usize::from(query[i - 1] != window[j - 1]);
            let deletion = previous[j] + 1;
            let insertion = current[j - 1] + 1;
            current[j] = substitution.min(deletion).min(insertion);
            current_start[j] = if current[j] == substitution {
                previous_start[j - 1]
            } else if current[j] == deletion {
                previous_start[j]
            } else {
                current_start[j - 1]
            };
        }
        std::mem::swap(&mut previous, &mut current);
        std::mem::swap(&mut previous_start, &mut current_start);
    }
    debug_assert_eq!(previous[width], best_dist);

    AlignmentResult {
        edit_distance: best_dist,
        locations: vec![(offset + previous_start[width], best_end)],
        alignment: None,
    }
}

#[derive(Debug, Clone)]
pub struct AlignmentResult {
    pub edit_distance: usize,
    pub locations: Vec<(usize, usize)>,
    pub alignment: Option<String>,
}

pub fn calculate_identity(edit_distance: usize, alignment_length: usize) -> f64 {
    if alignment_length == 0 {
        return 0.0;
    }
    1.0 - (edit_distance as f64 / alignment_length as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random_sequence(length: usize, alphabet: &[u8], state: &mut u64) -> Vec<u8> {
        (0..length)
            .map(|_| {
                *state ^= *state << 13;
                *state ^= *state >> 7;
                *state ^= *state << 17;
                alphabet[*state as usize % alphabet.len()]
            })
            .collect()
    }

    #[test]
    fn identity_screen_keeps_short_padded_matches_at_every_tile_offset() {
        let mut seed = 0x1658_c704;
        let query = random_sequence(1024, b"ACGT", &mut seed);
        let matcher = RefindMatcher::new(&query).unwrap();
        assert!(!matcher.possible_high_identity(&vec![b'A'; 5000]));
        for start in 0..12 {
            let mut core = vec![b'T'; start];
            core.extend_from_slice(&query[..205]);
            for index in [15, 65, 115, 165] {
                core[start + index] = b'A';
            }
            assert!(matcher.possible_high_identity(&core));
            let mut long = vec![b'T'; 3 * query.len()];
            long.extend_from_slice(&core);
            assert!(matcher.possible_high_identity(&long));
            long.extend_from_slice(&vec![b'T'; 3 * query.len()]);
            assert!(!matcher.possible_high_identity(&long));
        }
    }

    #[test]
    fn exact_winner_screen_keeps_competing_spans_across_window_boundaries() {
        let mut seed = 0x79c6_29a1;
        for len in [128, 129, 255, 512, 1001] {
            let query = random_sequence(len, b"ACGT", &mut seed);
            let matcher = RefindMatcher::new(&query).unwrap();
            let tail = matcher.unmatched_tail.unwrap();
            let limit = (len + 5 * tail).div_ceil(4);
            let mut exact = query.clone();
            exact.extend_from_slice(&query);
            let unrelated = vec![b'A'; 3 * len];
            let winner = matcher.dominant_exact([&unrelated, &exact]).unwrap();
            assert_eq!(winner[0], None);
            assert_eq!(winner[1].unwrap().start, len / 2 + len);
            assert!(matcher.dominant_exact([&query, &query]).is_none());
            for offset in [0, 1, len - 1, len, len + 3] {
                let mut other = random_sequence(offset, b"ACGT", &mut seed);
                let mut copy = query.clone();
                for _ in 0..tail {
                    copy.remove(seed as usize % copy.len());
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                }
                for _ in 0..limit + tail {
                    copy.insert(seed as usize % copy.len(), b'T');
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                }
                other.extend(copy);
                assert!(matcher.can_tie_exact(&other));
            }
        }
    }

    #[test]
    fn strict_window_preserves_scored_hits_including_terminal_insertions() {
        let mut seed = 0x25c4_7f31;
        let mut scratch = RefindScratch::default();
        let mut rejected = 0;
        let mut padded_hits = 0;
        for case in 0..480 {
            let n = [128, 129, 191, 256, 513, 1000][case % 6];
            let query = random_sequence(n, b"ACGT", &mut seed);
            let mut core = random_sequence(3 * n, b"ACGT", &mut seed);
            match case / 6 % 7 {
                0 => core[n..2 * n].copy_from_slice(&query),
                1 => {
                    core[n..2 * n].copy_from_slice(&query);
                    for base in core[n..2 * n].iter_mut().step_by(51) {
                        *base = b'A';
                    }
                }
                2 => core[3 * n - n / 3..].copy_from_slice(&query[..n / 3]),
                3 => core.truncate(n / 3),
                4 => {
                    core[..n].copy_from_slice(&query);
                    core[2 * n..].copy_from_slice(&query);
                    core.truncate(3 * n - n / 2);
                }
                5 => {
                    core[n..2 * n].copy_from_slice(&query);
                    core.drain(n..n + n / 8);
                    core.insert(n + n / 3, b'T');
                }
                _ => {}
            }
            let target = [vec![b'E'; n / 2], core, vec![b'E'; n / 2]].concat();
            let matcher = RefindMatcher::new(&query).unwrap();
            let expected = matcher.align_with_scratch(&target, &mut scratch).unwrap();
            let bases = target[expected.start..expected.end]
                .iter()
                .filter(|&&b| b != b'E')
                .count();
            let identity =
                1.0 - (expected.distance - expected.terminal_insertions) as f64 / bases as f64;
            for (threshold, prop_match) in [(0.98, 0.2), (0.8, 0.7)] {
                let filter = matcher.window_filter(threshold, prop_match);
                let found = if filter == WindowFilter::HighIdentity
                    && !matcher.possible_high_identity(&target[n / 2..target.len() - n / 2])
                {
                    None
                } else {
                    matcher.align_window(&target, &mut scratch, filter)
                };
                if found.is_some() || (bases as f64 / n as f64 > prop_match && identity > threshold)
                {
                    assert_eq!(found, Some(expected), "case {case} {filter:?}");
                    if expected.terminal_insertions > n / 10 && identity > 0.98 {
                        padded_hits += 1;
                    }
                } else {
                    rejected += 1;
                }
            }
        }
        assert!(rejected > 0 && padded_hits > 0);
    }

    #[test]
    fn limited_single_pass_is_exact_or_reports_nothing() {
        // The limited scan must return exactly the unlimited endpoints whenever
        // the optimum is within the limit, and nothing otherwise.
        let mut seed = 0x51ed_2701_9c3b_77a1u64;
        let mut scratch = RefindScratch::default();
        for case in 0..900 {
            let length = [
                1, 5, 40, 63, 64, 65, 100, 127, 128, 129, 200, 300, 520, 1100,
            ][case % 14];
            let alphabet: &[u8] = if case % 3 == 0 { b"ACGTNEX" } else { b"ACGT" };
            let query = random_sequence(length, alphabet, &mut seed);
            let mut target = random_sequence(length * 4 + 31, alphabet, &mut seed);
            // Plant a mutated copy of the query (substitutions and indels).
            if case % 5 != 0 {
                let mut copy = query.clone();
                let rate = [0usize, 50, 20, 9, 4][case % 5];
                if rate > 0 {
                    let mut index = (seed as usize) % rate.max(1);
                    while index < copy.len() {
                        seed ^= seed << 13;
                        seed ^= seed >> 7;
                        seed ^= seed << 17;
                        match seed % 3 {
                            0 => copy[index] = b"ACGT"[(seed >> 8) as usize % 4],
                            1 => {
                                copy.insert(index, b"ACGT"[(seed >> 8) as usize % 4]);
                            }
                            _ => {
                                copy.remove(index);
                            }
                        }
                        index += 1 + (seed >> 16) as usize % rate;
                    }
                }
                let at = (seed as usize) % (target.len() - copy.len().min(target.len()) + 1);
                let end = (at + copy.len()).min(target.len());
                target.splice(at..end, copy.iter().copied());
                if case % 7 == 0 {
                    // A second, identical copy creates endpoint ties.
                    target.extend(&copy);
                }
            }
            if case % 4 == 0 {
                let padding = length / 2;
                target = [vec![b'E'; padding], target, vec![b'E'; padding]].concat();
            }
            let matcher = RefindMatcher::new(&query).unwrap();
            let full = matcher
                .single_pass_endpoints_within(&target, &mut scratch, length)
                .unwrap();
            let mut expected = (usize::MAX, 0, 0);
            for (end, distance) in matcher.matcher.find_all_end(&target, length) {
                if distance < expected.0 {
                    expected = (distance, end + 1, end + 1);
                } else if distance == expected.0 {
                    expected.2 = end + 1;
                }
            }
            assert_eq!(full, expected, "case {case}");
            assert_eq!(
                matcher.single_pass_endpoints(&target, &mut scratch),
                Some(full)
            );
            let limits = [0, 1, 2, 3, 8, 16, 33, 63, 64, 65, 100, 130, 200, 400];
            for limit in limits.into_iter().chain([
                full.0.saturating_sub(1),
                full.0,
                full.0 + 1,
                length / 8 + 8,
            ]) {
                let limited = matcher.single_pass_endpoints_within(&target, &mut scratch, limit);
                if full.0 <= limit {
                    assert_eq!(limited, Some(full), "case {case} limit {limit}");
                } else {
                    assert_eq!(limited, None, "case {case} limit {limit}");
                }
            }
        }
    }

    #[test]
    fn wildcard_runs_preserve_bounded_endpoints_and_traceback() {
        let mut scratch = RefindScratch::default();
        let mut seed = 0xc98d5a41u64;
        for n in [1, 63, 64, 65, 128, 129, 193] {
            for alphabet in [&b"ACGT"[..], b"ACGTE", b"N", b"acgt"] {
                let query = random_sequence(n, alphabet, &mut seed);
                let matcher = RefindMatcher::new(&query).unwrap();
                for (prefix, middle, suffix) in [
                    (n + 1, &b""[..], 0),
                    (0, &b"T"[..], n + 4),
                    (n / 2, &b"NNXX"[..], n / 2),
                    (0, query.as_slice(), n),
                    (n + 2, query.as_slice(), n + 1),
                ] {
                    let target = [vec![b'E'; prefix], middle.to_vec(), vec![b'E'; suffix]].concat();
                    let mut expected = (usize::MAX, 0, 0);
                    for (end, distance) in matcher.matcher.find_all_end(&target, n) {
                        if distance < expected.0 {
                            expected = (distance, end + 1, end + 1);
                        } else if distance == expected.0 {
                            expected.2 = end + 1;
                        }
                    }
                    for limit in [0, expected.0.saturating_sub(1), expected.0, n] {
                        assert_eq!(
                            matcher.single_pass_endpoints_within(&target, &mut scratch, limit),
                            (expected.0 <= limit).then_some(expected)
                        );
                    }
                    assert_eq!(
                        matcher.align_with_scratch(&target, &mut scratch),
                        full_refind(&query, &target)
                    );
                }
            }
        }
    }

    #[test]
    fn single_pass_matches_full_scan_across_blocks_and_ties() {
        let mut seed = 0x2d98_039f_b369_a3acu64;
        let mut scratch = RefindScratch::default();
        for case in 0..1800 {
            let length = [1, 2, 63, 64, 65, 127, 128, 129, 256, 511, 1024][case % 11];
            let alphabet: &[u8] = if case % 2 == 0 { b"ACGT" } else { b"ACGTNEX" };
            let query = random_sequence(length, alphabet, &mut seed);
            let mut target = random_sequence(length * 3 + 7, alphabet, &mut seed);
            match case % 7 {
                0 => target.truncate(1),
                1 => {
                    target[..length].copy_from_slice(&query);
                    target[2 * length..3 * length].copy_from_slice(&query);
                }
                2 => {
                    target[..length].copy_from_slice(&query);
                    target[2 * length..3 * length].copy_from_slice(&query);
                    target[length / 2] = b'Z';
                    target[2 * length + length / 2] = b'Z';
                }
                3 => drop(target.splice(0..0, vec![b'E'; length / 2])),
                4 => target.extend(&query),
                _ => {}
            }
            let matcher = RefindMatcher::new(&query).unwrap();
            let mut expected = (usize::MAX, 0, 0);
            for (end, distance) in matcher.matcher.find_all_end(&target, length) {
                if distance < expected.0 {
                    expected = (distance, end + 1, end + 1);
                } else if distance == expected.0 {
                    expected.2 = end + 1;
                }
            }
            assert_eq!(
                matcher.single_pass_endpoints(&target, &mut scratch),
                Some(expected),
                "case {case}"
            );
            if case < 220 {
                assert_eq!(
                    matcher.align_with_scratch(&target, &mut scratch),
                    Some(scalar_recovery_comparator(&matcher, &target)),
                    "recovered alignment for case {case}"
                );
            }
        }
    }

    #[test]
    fn compact_global_masks_preserve_matches_for_every_target_byte() {
        let all_bytes: Vec<_> = (u8::MIN..=u8::MAX).collect();
        let mut sparse_query = b"ACGTNEX".repeat(10);
        sparse_query.push(b'A');
        for query in [&sparse_query, &all_bytes] {
            for query in [query.clone(), query.iter().rev().copied().collect()] {
                let pattern = GlobalPattern::new(query.iter().copied());
                let blocks = query.len().div_ceil(64);
                for target in u8::MIN..=u8::MAX {
                    let slot = usize::from(pattern.slots[usize::from(target)]);
                    for (block, bases) in query.chunks(64).enumerate() {
                        let expected = bases.iter().enumerate().fold(0, |mask, (i, &base)| {
                            mask | (u64::from(refind_equal(base, target)) << i)
                        });
                        assert_eq!(pattern.masks[slot * blocks + block], expected);
                    }
                }
                if query.len() == sparse_query.len() {
                    assert_eq!(pattern.masks.len(), 8 * blocks);
                }
            }
        }
    }

    #[test]
    fn global_bit_columns_match_scalar_cells_across_block_boundaries() {
        let mut seed = 0x73ac_49b1_02u64;
        let mut scratch = RefindScratch::default();
        for length in [1, 2, 63, 64, 65, 127, 128, 129, 257] {
            let query = random_sequence(length, b"ACGTNEXac?", &mut seed);
            let target = random_sequence(length + 17, b"ACGTNEXac?", &mut seed);
            let pattern = GlobalPattern::new(query.iter().copied());
            pattern.reset(&mut scratch.states);
            scratch.columns.clear();
            scratch.col_bands.clear();
            let mut previous: Vec<_> = (0..=length).collect();
            let mut current = vec![0; length + 1];
            for (column, &base) in target.iter().enumerate() {
                pattern.advance(&mut scratch.states, base);
                scratch.col_bands.push(ColumnBand {
                    offset: scratch.columns.len(),
                    low: 0,
                    high: scratch.states.len() as u32,
                });
                scratch.columns.extend_from_slice(&scratch.states);
                current[0] = column + 1;
                for row in 1..=length {
                    current[row] = (previous[row] + 1)
                        .min(current[row - 1] + 1)
                        .min(previous[row - 1] + usize::from(!refind_equal(query[row - 1], base)));
                }
                for (row, &expected) in current.iter().enumerate() {
                    assert_eq!(
                        scratch.distance(&pattern, row, column + 1),
                        expected,
                        "length={length} row={row} column={column}"
                    );
                }
                std::mem::swap(&mut previous, &mut current);
            }
        }
    }

    #[test]
    fn adaptive_refind_preserves_ambiguous_indels_ties_and_reused_state() {
        let mut seed = 0x8bc4_5921_dfe3u64;
        let mut scratch = RefindScratch::default();
        for case in 0..400 {
            let length = 1 + case % 260;
            let query = random_sequence(length, b"ACGTNEX", &mut seed);
            let mut target = match case % 4 {
                0 => random_sequence(length * 2 + 9, b"ACGTNEX", &mut seed),
                1 => query.clone(),
                2 => query[..length / 2 + 1].to_vec(),
                _ => [query.as_slice(), b"TTGAC", query.as_slice()].concat(),
            };
            if case % 4 != 0 {
                for index in (0..target.len()).step_by(7) {
                    target[index] = b"ACGT"[index % 4];
                }
                target.insert(target.len() / 2, b'C');
                target.remove(target.len() / 3);
            }
            let padding = length / 2;
            let target = [vec![b'E'; padding], target, vec![b'E'; padding]].concat();
            let matcher = RefindMatcher::new(&query).unwrap();
            let expected = full_refind(&query, &target);
            assert_eq!(
                matcher.align_with_scratch(&target, &mut scratch),
                expected,
                "case={case} query={query:?} target={target:?}"
            );
            assert_eq!(matcher.align_with_scratch(b"", &mut scratch), None);
        }
        for length in [63, 64, 65, 127, 128, 129, 1024] {
            let query = random_sequence(length, b"ACGT", &mut seed);
            let mut target = random_sequence(length * 3, b"ACGT", &mut seed);
            target.extend(&query);
            target.extend(&query);
            let matcher = RefindMatcher::new(&query).unwrap();
            assert_eq!(
                matcher.align_with_scratch(&target, &mut scratch),
                full_refind(&query, &target)
            );
        }
    }

    #[test]
    fn block_recovery_band_matches_full_traceback() {
        // Multi-block queries with divergence high enough that recovery takes
        // the bit-parallel (not the scalar banded) path, so the band limits in
        // `find_start` and the forward pass are exercised at many offsets,
        // including copies near both ends of the padded target and endpoint ties.
        let mut seed = 0x6a09_e667_f3bc_c908u64;
        let mut scratch = RefindScratch::default();
        for case in 0..360 {
            let length = [65, 100, 127, 128, 129, 191, 192, 193, 300, 520, 700][case % 11];
            let alphabet: &[u8] = if case % 3 == 0 { b"ACGTNEX" } else { b"ACGT" };
            let query = random_sequence(length, alphabet, &mut seed);
            let mut copy = query.clone();
            let rate = [2usize, 3, 4, 6, 9, 15][case % 6];
            let mut index = 0;
            while index < copy.len() {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                match seed % 3 {
                    0 => copy[index] = b"ACGT"[(seed >> 8) as usize % 4],
                    1 => copy.insert(index, b"ACGT"[(seed >> 8) as usize % 4]),
                    _ => drop(copy.remove(index)),
                }
                index += 1 + (seed >> 16) as usize % rate;
            }
            let flank = [0, 3, length / 3, length][case % 4];
            let mut target = random_sequence(flank, b"ACGT", &mut seed);
            target.extend(&copy);
            target.extend(random_sequence(
                [length, 0, 7][case % 3],
                b"ACGT",
                &mut seed,
            ));
            if case % 5 == 0 {
                target.extend(&copy);
            }
            let padding = length / 2;
            let target = [vec![b'E'; padding], target, vec![b'E'; padding]].concat();
            let matcher = RefindMatcher::new(&query).unwrap();
            assert_eq!(
                matcher.align_with_scratch(&target, &mut scratch),
                full_refind(&query, &target),
                "case={case} length={length} rate={rate}"
            );
        }
    }

    fn scalar_recovery_comparator(matcher: &RefindMatcher, target: &[u8]) -> RefindAlignment {
        let mut best = usize::MAX;
        let mut first_end = 0;
        let mut last_end = 0;
        for (end, distance) in matcher.matcher.find_all_end(target, matcher.length) {
            if distance < best {
                best = distance;
                first_end = end + 1;
                last_end = end + 1;
            } else if distance == best {
                last_end = end + 1;
            }
        }
        if best == 0 {
            return RefindAlignment {
                distance: 0,
                start: last_end - matcher.length,
                end: last_end,
                terminal_insertions: 0,
            };
        }
        matcher.recover_banded(
            target,
            best,
            first_end,
            last_end,
            &mut RefindScratch::default(),
        )
    }

    #[test]
    #[ignore = "manual release-mode synthetic timing; not a whole-pipeline benchmark"]
    fn refind_kernel_timing() {
        use std::hint::black_box;
        use std::time::{Duration, Instant};
        let mut seed = 0x783c_1bfe_943du64;
        for (label, length, window, change_every) in [
            ("near-match", 1200, 12000, 50),
            ("divergent-match", 1200, 12000, 5),
            ("unrelated", 1200, 12000, 0),
            ("long-divergent", 3000, 16000, 5),
        ] {
            let query = random_sequence(length, b"ACGT", &mut seed);
            let mut target = random_sequence(window, b"ACGT", &mut seed);
            if change_every != 0 {
                let offset = window / 3;
                target[offset..offset + length].copy_from_slice(&query);
                for position in (offset..offset + length).step_by(change_every) {
                    target[position] = match target[position] {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    };
                }
            }
            let target = [vec![b'E'; length / 2], target, vec![b'E'; length / 2]].concat();
            let matcher = RefindMatcher::new(&query).unwrap();
            let mut scratch = RefindScratch::default();
            assert_eq!(
                matcher.align_with_scratch(&target, &mut scratch).unwrap(),
                scalar_recovery_comparator(&matcher, &target)
            );
            let mut scalar = Vec::new();
            let mut optimized = Vec::new();
            for round in 0..7 {
                for old in if round % 2 == 0 {
                    [true, false]
                } else {
                    [false, true]
                } {
                    let start = Instant::now();
                    for _ in 0..4 {
                        if old {
                            black_box(scalar_recovery_comparator(
                                black_box(&matcher),
                                black_box(&target),
                            ));
                        } else {
                            black_box(matcher.align_with_scratch(black_box(&target), &mut scratch));
                        }
                    }
                    if old {
                        scalar.push(start.elapsed());
                    } else {
                        optimized.push(start.elapsed());
                    }
                }
            }
            scalar.sort();
            optimized.sort();
            let per_call = |duration: Duration| duration.as_secs_f64() * 1000.0 / 4.0;
            eprintln!(
                "{label}: scalar_recovery_ms={:.3} optimized_ms={:.3} ratio={:.2}x",
                per_call(scalar[3]),
                per_call(optimized[3]),
                scalar[3].as_secs_f64() / optimized[3].as_secs_f64()
            );
        }
    }

    fn full_refind(query: &[u8], target: &[u8]) -> Option<RefindAlignment> {
        if query.is_empty() || target.is_empty() {
            return None;
        }
        let matcher = RefindMatcher::new(query)?;
        let mut best = usize::MAX;
        let mut first_end = 0;
        let mut last_end = 0;
        for (end, distance) in matcher.matcher.find_all_end(target, query.len()) {
            if distance < best {
                best = distance;
                first_end = end + 1;
                last_end = end + 1;
            } else if distance == best {
                last_end = end + 1;
            }
        }
        if best == usize::MAX {
            return None;
        }
        if best == 0 {
            return Some(RefindAlignment {
                distance: 0,
                start: last_end - query.len(),
                end: last_end,
                terminal_insertions: 0,
            });
        }
        let find_start = |end: usize| {
            let cap = best + 1;
            let mut previous: Vec<usize> = (0..=query.len()).map(|i| i.min(cap)).collect();
            let mut current = vec![cap; query.len() + 1];
            let mut start = None;
            for j in 1..=end.min(query.len().saturating_add(best)) {
                current.fill(cap);
                current[0] = j.min(cap);
                for i in j.saturating_sub(best).max(1)..=j.saturating_add(best).min(query.len()) {
                    let diagonal = previous[i - 1]
                        + usize::from(!refind_equal(query[query.len() - i], target[end - j]));
                    current[i] = diagonal
                        .min(previous[i] + 1)
                        .min(current[i - 1] + 1)
                        .min(cap);
                }
                if current[query.len()] == best {
                    start = Some(end - j);
                }
                std::mem::swap(&mut previous, &mut current);
            }
            start.expect("optimal alignment has a start")
        };
        let start = find_start(last_end);
        let first_start = if first_end == last_end {
            start
        } else {
            find_start(first_end)
        };
        let first_target = &target[first_start..first_end];
        let width = first_target.len();
        let cap = best + 1;
        let mut previous: Vec<usize> = (0..=width).map(|j| j.min(cap)).collect();
        let mut current = vec![cap; width + 1];
        let mut paths = vec![0u8; (query.len() + 1) * (width + 1)];
        for i in 1..=query.len() {
            current.fill(cap);
            current[0] = i.min(cap);
            paths[i * (width + 1)] = 1;
            for j in i.saturating_sub(best).max(1)..=i.saturating_add(best).min(width) {
                let insertion = previous[j] + 1;
                let deletion = current[j - 1] + 1;
                let diagonal =
                    previous[j - 1] + usize::from(!refind_equal(query[i - 1], first_target[j - 1]));
                current[j] = insertion.min(deletion).min(diagonal).min(cap);
                paths[i * (width + 1) + j] = if current[j] == insertion {
                    1
                } else if current[j] == deletion {
                    2
                } else {
                    0
                };
            }
            std::mem::swap(&mut previous, &mut current);
        }
        let (mut i, mut j) = (query.len(), width);
        let mut operations = Vec::new();
        while i > 0 || j > 0 {
            let op = if i == 0 {
                2
            } else {
                paths[i * (width + 1) + j]
            };
            operations.push(op);
            match op {
                0 => {
                    i -= 1;
                    j -= 1;
                }
                1 => i -= 1,
                _ => j -= 1,
            }
        }
        Some(RefindAlignment {
            distance: best,
            start,
            end: last_end,
            terminal_insertions: operations.iter().take_while(|&&op| op == 1).count()
                + operations.iter().rev().take_while(|&&op| op == 1).count(),
        })
    }

    #[test]
    fn banded_refind_matches_full_traceback() {
        let mut sequences = vec![Vec::new()];
        for length in 1..=4 {
            for mut code in 0..3_usize.pow(length) {
                let mut sequence = Vec::new();
                for _ in 0..length {
                    sequence.push(b"ACN"[code % 3]);
                    code /= 3;
                }
                sequences.push(sequence);
            }
        }
        for query in &sequences {
            let matcher = RefindMatcher::new(query);
            for target in &sequences {
                let actual = matcher.as_ref().and_then(|matcher| matcher.align(target));
                assert_eq!(
                    actual,
                    full_refind(query, target),
                    "query={query:?}, target={target:?}"
                );
            }
        }
        for length in [63, 64, 65, 127, 128, 129, 257] {
            let query: Vec<_> = (0..length)
                .map(|i| b"ACGTNE"[(i * 7 + i / 3) % 6])
                .collect();
            let mut target = b"GGTTA".to_vec();
            target.extend(&query);
            target[length / 2] = b'C';
            target.remove(length / 3);
            target.insert(length / 4, b'T');
            target.extend(b"CCA");
            let matcher = RefindMatcher::new(&query).unwrap();
            assert_eq!(matcher.align(&target), full_refind(&query, &target));
        }
    }

    fn full_table_alignment(query: &[u8], target: &[u8], limit: usize) -> AlignmentResult {
        let m = query.len();
        let n = target.len();
        let mut result = AlignmentResult {
            edit_distance: usize::MAX,
            locations: Vec::new(),
            alignment: None,
        };
        if m == 0 || n == 0 {
            return result;
        }
        let mut dp = vec![vec![0; n + 1]; m + 1];
        let mut traceback = vec![vec![(0, 0); n + 1]; m + 1];
        for i in 0..=m {
            dp[i][0] = i;
        }
        for i in 1..=m {
            for j in 1..=n {
                let substitution = dp[i - 1][j - 1] + usize::from(query[i - 1] != target[j - 1]);
                let deletion = dp[i - 1][j] + 1;
                let insertion = dp[i][j - 1] + 1;
                dp[i][j] = substitution.min(deletion).min(insertion);
                traceback[i][j] = if dp[i][j] == substitution {
                    (i - 1, j - 1)
                } else if dp[i][j] == deletion {
                    (i - 1, j)
                } else {
                    (i, j - 1)
                };
            }
        }
        let mut end = 0;
        for j in 1..=n {
            if dp[m][j] < result.edit_distance {
                result.edit_distance = dp[m][j];
                end = j;
            }
        }
        if result.edit_distance > limit {
            result.edit_distance = usize::MAX;
            return result;
        }
        let (mut i, mut j) = (m, end);
        while i > 0 {
            (i, j) = traceback[i][j];
        }
        result.locations.push((j, end));
        result
    }

    #[test]
    fn bit_parallel_alignment_preserves_distances_locations_and_ties() {
        let mut sequences = vec![Vec::new()];
        for length in 1..=5 {
            for bits in 0..(1 << length) {
                sequences.push(
                    (0..length)
                        .map(|bit| if bits & (1 << bit) == 0 { b'A' } else { b'C' })
                        .collect(),
                );
            }
        }
        for query in &sequences {
            for target in &sequences {
                for limit in [0, 1, 2, 4, usize::MAX] {
                    let expected = full_table_alignment(query, target, limit);
                    let actual = align_sequences(query, target, limit);
                    assert_eq!(
                        (actual.edit_distance, actual.locations),
                        (expected.edit_distance, expected.locations),
                        "query={query:?}, target={target:?}, limit={limit}"
                    );
                }
            }
        }
    }

    #[test]
    fn bit_parallel_alignment_preserves_multiblock_indels() {
        for length in [63, 64, 65, 127, 128, 129, 257] {
            let query: Vec<_> = (0..length).map(|i| b"ACGT"[i % 4]).collect();
            let mut target = b"TTTTTT".to_vec();
            target.extend(&query);
            target.insert(length / 2, b'A');
            target.remove(length / 3);
            target[length / 4] = b'N';
            target.extend(b"TTTTTT");
            for limit in [0, 1, 2, 3, usize::MAX] {
                let expected = full_table_alignment(&query, &target, limit);
                let actual = align_sequences(&query, &target, limit);
                assert_eq!(
                    (actual.edit_distance, actual.locations),
                    (expected.edit_distance, expected.locations)
                );
            }
        }
    }

    #[test]
    fn bit_parallel_alignment_searches_long_contigs() {
        let query = vec![b'C'; 96];
        let mut target = vec![b'G'; 100_000];
        target.extend(&query);
        target.extend(&query);
        let actual = align_sequences(&query, &target, 0);
        assert_eq!(actual.edit_distance, 0);
        assert_eq!(actual.locations, vec![(100_000, 100_096)]);
    }

    #[test]
    fn test_exact_match() {
        let query = b"ACGT";
        let target = b"ACGT";
        let result = align_sequences(query, target, 10);
        assert_eq!(result.edit_distance, 0);
    }

    #[test]
    fn test_with_mismatches() {
        let query = b"ACGT";
        let target = b"ACTT";
        let result = align_sequences(query, target, 10);
        assert!(result.edit_distance <= 1);
    }

    #[test]
    fn test_linear_space_hw_distance_matches_full_alignment() {
        let sequences = [
            b"A".as_slice(),
            b"C".as_slice(),
            b"AA".as_slice(),
            b"AC".as_slice(),
            b"CA".as_slice(),
            b"CC".as_slice(),
            b"AAA".as_slice(),
            b"AAC".as_slice(),
            b"ACA".as_slice(),
            b"ACC".as_slice(),
        ];

        for query in sequences {
            for target in sequences {
                let mut scratch = HwEditScratch::default();
                let expected = align_sequences(query, target, usize::MAX).edit_distance;
                assert_eq!(scratch.distance(query, target), expected);
                for limit in 0..=3 {
                    let bounded = scratch.distance_with_limit(query, target, limit);
                    let expected = (expected <= limit).then_some(expected);
                    assert_eq!(bounded, expected);
                }
            }
        }
    }
}
