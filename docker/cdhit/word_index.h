// SPDX-License-Identifier: GPL-2.0-or-later
// Rustaroo's CD-HIT 4.8.1 modifications, 2026-12-14.

// In a zero-centered band, identical proteins can only improve by following
// the diagonal when every residue's self-score is positive and maximal.
// For a single-diagonal band, verify the traceback's endpoint conditions.
static bool diagonal_protein_hit(const char *a, const char *b, int length,
                                 bool single, const ScoreMatrix &scores,
                                 int &identical, float &distance, int *coverage)
{
    if (length < 2 || a[0] != b[0]) return false;
    int matches = length;
    if (!single) {
        if (scores.gap >= 0 || scores.ext_gap >= 0 || memcmp(a, b, length)) return false;
        unsigned seen = 0;
        for (int i = 0; i < length; ++i) {
            const unsigned key = a[i];
            if (seen & (1u << key)) continue;
            seen |= 1u << key;
            const int *row = scores.matrix[key];
            if (row[key] <= 0 || row[key] < *std::max_element(row, row + MAX_AA)) return false;
        }
    } else {
        const int first = scores.matrix[int(a[0])][int(b[0])];
        if (first <= 0) return false;
        int64_t score = first + 4, peak = score;
        for (int i = 1; i < length; ++i) {
            const int s = scores.matrix[int(a[i])][int(b[i])];
            score += s + (s > 0 ? 4 : 0);
            if (score <= first + 4) return false;
            peak = max(peak, score);
            matches -= a[i] != b[i];
        }
        if (score != peak) return false;
    }
    identical = matches;
    distance = (length - matches) / float(length);
    coverage[0] = coverage[2] = coverage[4] = 0;
    coverage[1] = coverage[3] = length - 1;
    return true;
}

// Representatives are appended longest first, and postings in representative
// order. Removing a length-ineligible prefix leaves every eligible tie intact.
static int first_eligible(const WordTable &table, int limit)
{
    const auto &reps = table.sequences;
    if (reps.empty() || reps.front()->size <= limit) return 0;
    return std::lower_bound(reps.begin(), reps.end(), limit,
        [](const Sequence *rep, int length) { return rep->size > length; }) - reps.begin();
}

static bool protein_repeat_mode(const Options &opt)
{
    return !opt.isEST && opt.NAA == 5 && NAA1 == MAX_UAA && !opt.frag_size &&
           !opt.has2D && !opt.store_disk && !opt.max_memory && opt.global_identity &&
           opt.cluster_best && !opt.useDistance && opt.diff_cutoff > 0 && opt.cluster_thd >= 0.95;
}

// Count missing occurrences, not distinct words. If even the union of all
// postings from `first` onwards cannot meet CountWords' threshold, no single
// representative can. A short inconclusive probe falls back to CountWords.
static bool no_protein_candidate(const WordTable &table, const Sequence &query,
                                 int first, int required)
{
    if (first == table.sequences.size()) return true;
    const int n = query.size - 4;
    int allowed = n - required;
    if (allowed < 0) return true;
    const int probes = min(n, 2 * (allowed + 1));
    const char *s = query.data;
    int key = ((s[0] * MAX_UAA + s[1]) * MAX_UAA + s[2]) * MAX_UAA + s[3];
    for (int i = 0; i < probes; ++i) {
        key = key * MAX_UAA + s[i + 4];
        const auto &row = table.indexCounts[key];
        if ((!row.size || row.items[row.size - 1].index < first) && --allowed < 0)
            return true;
        key -= s[i] * NAA4;
    }
    return false;
}

// Only the serial inserter uses this cache. A successful best-hit query
// keeps its data until the table is retired. Reuse its result only if no
// appended representative can compete, including on a tie. Hash collisions
// lose reuse, never identity checks.
static ProteinHit &protein_slot(WordTable &table, const Sequence &query)
{
    if (table.protein_hits.empty()) table.protein_hits.resize(8192);
    const size_t key = std::hash<string_view>{}(string_view(query.data, query.size));
    return table.protein_hits[key % table.protein_hits.size()];
}

static void copy_protein_hit(Sequence &query, const Sequence &winner)
{
    query.identity = winner.identity;
    query.distance = winner.distance;
    query.cluster_id = winner.cluster_id;
    std::copy(winner.coverage, winner.coverage + 4, query.coverage);
}

static bool reuse_protein_hit(ProteinHit &hit, const WordTable &table,
                              Sequence &query, int required)
{
    const Sequence *prev = hit.query;
    if (!prev || prev->size != query.size || memcmp(prev->data, query.data, query.size) ||
        !no_protein_candidate(table, query, hit.checked, required)) return false;
    hit.checked = table.sequences.size();
    if (prev->identity > query.identity) copy_protein_hit(query, *prev);
    return true;
}

// The input is sorted by length. Only integer links survive this pass;
// the temporary views never outlive the sequence data.
struct ProteinLink { int previous = -1, next = -1; };

static vector<ProteinLink> protein_links(const Vector<Sequence*> &sequences)
{
    vector<ProteinLink> links(sequences.size());
    std::unordered_map<string_view, int> last;
    for (int i = 0; i < sequences.size(); ++i) {
        const auto *seq = sequences[i];
        if (i && sequences[i - 1]->size != seq->size) last.clear();
        auto [entry, inserted] = last.try_emplace(string_view(seq->data, seq->size), i);
        if (inserted) continue;
        int &previous = entry->second;
        links[previous].next = i;
        links[i].previous = previous;
        previous = i;
    }
    return links;
}

// The first copy in [begin,end) owns this chain for the whole parallel
// pass. Equal starting scores see the same strict improvements in a frozen
// table. Never propagate a tie or cross into the serial insertion range.
static bool check_frozen(SequenceDB &db, const vector<ProteinLink> &links,
                         int j, int begin, int end, WordTable &table,
                         WorkingParam &param, WorkingBuffer &buf, const Options &opt)
{
    if (!links.empty() && links[j].previous >= begin) return false;
    auto *query = db.sequences[j];
    const float before = query->identity;
    const int improved = db.CheckOne(query, table, param, buf, opt);
    if (links.empty()) return true;
    for (int k = links[j].next; k >= 0 && k < end; k = links[k].next) {
        auto *other = db.sequences[k];
        if (other->identity != before) db.CheckOne(other, table, param, buf, opt);
        else if (improved) copy_protein_hit(*other, *query);
    }
    return true;
}

// CD-HIT caps a proposed block after scanning it. Never scan past the
// first record that forces this cap. The longest remaining sequence also
// gives an upper bound on every per-record charge, including integer rounding.
static int protein_plan_end(int start, int n, int threads)
{
    const int cap = max(10000, (n - start) / (2 + threads));
    return start + min(n - start, cap + 1);
}

// The 21^5 possible five-residue keys fit in 22 bits. Reuse the two
// existing encoding arrays; fragments still need their unsorted backup.
static void sort_five(int *words, int *backup, int n)
{
    int offsets[3][256] = {};
    for (int i = 0; i < n; ++i) {
        const unsigned key = backup[i];
        ++offsets[0][key & 255];
        ++offsets[1][(key >> 8) & 255];
        ++offsets[2][key >> 16];
    }
    for (int pass = 0; pass < 3; ++pass) {
        int start = 0;
        for (int &count : offsets[pass]) {
            const int end = start + count;
            count = start;
            start = end;
        }
        int *src = pass == 1 ? words : backup;
        int *dst = pass == 1 ? backup : words;
        for (int i = 0; i < n; ++i) {
            const int key = src[i];
            dst[offsets[pass][(key >> (8 * pass)) & 255]++] = key;
        }
    }
}

// Each occurrence not probed can contribute at most one to CountWords.
// If a match remains possible, defer to the original first-encounter order.
static bool no_candidate(const WordTable &table, int n, const int *words,
                         const INTs *copies, int required, uint32_t *counts,
                         IndexCount *touched)
{
    int first = 0;
    while (first < n && words[first] < 0) ++first;
    const int missing = n - first - required;
    if (missing < 0) return true;

    // During serial insertion, the preceding parallel batch has already
    // ruled out the frozen prefix. Only newly appended postings can win.
    const int *checked = table.checked.empty() ? nullptr : table.checked.data();
    int mass[32] = {};
    for (int i = first; i < n; i += copies[i]) {
        const unsigned size = table.indexCounts[words[i]].size - (checked ? checked[words[i]] : 0);
        mass[size ? 32 - __builtin_clz(size) : 0] += copies[i];
    }
    if (mass[0] > missing) return true;
    // The margin controls work only; the rejection bound uses actual probes.
    const int goal = missing + min(required, missing / 3 + 8);
    int probes = mass[0], bucket = 0;
    while (probes < goal) probes += mass[++bucket];
    const unsigned cutoff = 1u << bucket;
    const bool sparse = uint64_t(probes) * cutoff < table.sequences.size() / 2;
    int used = 0;
    for (int i = first; i < n; i += copies[i]) {
        const auto &row = table.indexCounts[words[i]];
        const int begin = checked ? checked[words[i]] : 0;
        if (unsigned(row.size - begin) >= cutoff) continue;
        const int weight = copies[i];
        if (sparse) {
            for (int k = begin; k < row.size; ++k) {
                const auto &hit = row.items[k];
                if (!counts[hit.index]) touched[used++].index = hit.index;
                counts[hit.index] += min(hit.count, weight);
            }
        } else {
            for (int k = begin; k < row.size; ++k) {
                const auto &hit = row.items[k];
                counts[hit.index] += min(hit.count, weight);
            }
        }
    }
    // Borrow CD-HIT's cleared per-worker mapping and restore it for fallback.
    uint32_t peak = 0;
    const int entries = sparse ? used : table.sequences.size();
    for (int k = 0; k < entries; ++k) {
        const int index = sparse ? touched[k].index : k;
        peak = max(peak, counts[index]);
        counts[index] = 0;
    }
    return peak < uint32_t(probes - missing);
}

// Reproduce EncodeWords' sorted runs, including masked words and zero repeats.
static int encode_seven(const char *bases, int length, int *words, INTs *copies)
{
    static thread_local INTs freq[16384];
    uint64_t used[256] = {};
    unsigned key = 0;
    int valid = 0, skipped = 0;
    for (int i = 0; i < length; ++i) {
        const unsigned base = bases[i];
        key = ((key << 2) | base) & 16383;
        valid = base < 4 ? valid + 1 : 0;
        if (valid >= 7) {
            ++freq[key];
            used[key >> 6] |= uint64_t(1) << (key & 63);
        } else if (i >= 6) {
            ++skipped;
        }
    }
    int pos = 0;
    auto emit = [&](int word, int count) {
        copies[pos] = count;
        words[pos++] = word;
        for (int j = 1; j < count; ++j) {
            copies[pos] = 0;
            words[pos++] = word;
        }
    };
    if (skipped) emit(-1, skipped);
    for (int i = 0; i < 256; ++i) {
        for (uint64_t mask = used[i]; mask; mask &= mask - 1) {
            const int word = i * 64 + __builtin_ctzll(mask);
            emit(word, freq[word]);
            freq[word] = 0;
        }
    }
    return skipped;
}

// Offsets for four-base words or residue pairs, followed by their positions.
// The index follows the active word table; long representatives use stock code.
template<bool dna>
static WordPositions index_positions(const char *bases, int length)
{
    if (length > UINT16_MAX) return {};
    constexpr int keys = dna ? 256 : MAX_UAA * MAX_UAA;
    constexpr int width = dna ? 4 : 2;
    WordPositions index;
    auto &positions = index.rows;
    positions.resize(keys + 1 + length - width + 1);
    uint16_t next[keys];
    for (int pass = 0; pass < 2; ++pass) {
        unsigned key = 0;
        int valid = 0;
        for (int i = 0; i < length; ++i) {
            const unsigned base = bases[i];
            if (dna) {
                key = ((key << 2) | base) & 255;
                valid = base < 4 ? valid + 1 : 0;
                if (valid < 4) continue;
            } else {
                if (!i) continue;
                key = bases[i - 1] * MAX_UAA + base;
            }
            if (!pass) ++positions[key + 1];
            else positions[keys + 1 + next[key]++] = i - width + 1;
        }
        if (!pass) {
            for (int k = 0; k < keys; ++k) {
                if (positions[k + 1]) index.present[k >> 6] |= uint64_t(1) << (k & 63);
                next[k] = positions[k];
                positions[k + 1] += positions[k];
            }
        }
    }
    return index;
}

// Visit every equal-key pair, just grouped by key. Each query position adds
// at most once per diagonal. For length <= 16383 the weighted sum (<= 4 per
// hit) fits in 16 bits and the packed signed int cannot overflow.
template<bool dna>
static void score_diagonals(const WordPositions &index, WorkingBuffer &buf,
                            int length, int nall)
{
    constexpr int keys = dna ? 256 : MAX_UAA * MAX_UAA;
    const auto *positions = index.rows.data();
    int *scores = buf.diag_score.data();
    memset(scores, 0, nall * sizeof(int));
    for (int i = 0; i < (keys + 63) / 64; ++i) {
        uint64_t common = index.present[i] & buf.present[i];
        for (; common; common &= common - 1) {
            const int key = i * 64 + __builtin_ctzll(common);
            const int start = positions[key], end = positions[key + 1];
            const int changes = key ^ (key >> 2);
            const int weight = dna
                ? 1 + bool(changes & 3) + bool(changes & 12) + bool(changes & 48)
                : 1 + (key / MAX_UAA != key % MAX_UAA);
            const int delta = (1 << 16) + weight;
            const INTs *query = buf.aap_list.data() + buf.aap_begin[key];
            for (int j = 0; j < buf.taap[key]; ++j) {
                int *row = scores + (length - 1 - query[j]);
                for (int k = start; k < end; ++k) row[positions[keys + 1 + k]] += delta;
            }
        }
    }
    for (int i = 0; i < nall; ++i) {
        buf.diag_score2[i] = scores[i] & 65535;
        scores[i] >>= 16;
    }
}
