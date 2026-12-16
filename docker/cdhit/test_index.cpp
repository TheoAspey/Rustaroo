// SPDX-License-Identifier: GPL-2.0-or-later
#include <algorithm>
#include <cassert>
#include <random>
#include "cdhit-common.h"
#include "word_index.h"

Options options;

static void test_protein_repeats(WorkingBuffer &buf, std::mt19937 &rng)
{
    options.NAA = 5;
    options.cluster_best = true;
    options.cluster_thd = options.diff_cutoff = 0.98;
    options.max_memory = 0;
    WordTable table(5, NAA5);
    WorkingParam param(0.98, 0.96, 0.9);
    SequenceDB db;
    Sequence first;
    first.Resize(240);
    for (int i = 0; i < first.size; ++i) first.data[i] = rng() % 20;
    Sequence middle(first), closer(first);
    for (int i : {30, 60, 90, 120, 150}) {
        closer.data[i] = (first.data[i] + 1) % 20;
        if (i <= 90) middle.data[i] = closer.data[i];
    }
    Sequence repeat(middle), later(middle), tie(middle);
    db.ClusterOne(&first, 0, table, param, buf, options);
    db.ClusterOne(&middle, 1, table, param, buf, options);
    assert(middle.identity > 0 && middle.cluster_id == first.cluster_id);
    db.ClusterOne(&repeat, 2, table, param, buf, options);
    assert(repeat.identity == middle.identity && repeat.cluster_id == middle.cluster_id);
    // An equal hit in an earlier table must win the tie.
    tie.identity = middle.identity;
    tie.cluster_id = 42;
    db.ClusterOne(&tie, 3, table, param, buf, options);
    assert(tie.cluster_id == 42);
    db.ClusterOne(&closer, 4, table, param, buf, options);
    assert(closer.cluster_id != first.cluster_id);
    db.ClusterOne(&later, 5, table, param, buf, options);
    assert(later.identity > middle.identity && later.cluster_id == closer.cluster_id);

    // A frozen range can split a chain at both ends. Compare its results
    // against separate lookups, including an earlier equally good hit.
    SequenceDB batch;
    for (int i = 0; i < 6; ++i) batch.sequences.Append(new Sequence(middle));
    batch.sequences[3]->identity = later.identity;
    batch.sequences[3]->cluster_id = 42;
    const auto links = protein_links(batch.sequences);
    for (int i = 1; i < 5; ++i)
        check_frozen(batch, links, i, 1, 5, table, param, buf, options);
    for (int i = 0; i < 6; ++i) {
        Sequence expected(middle);
        if (i == 3) {
            expected.identity = later.identity;
            expected.cluster_id = 42;
        }
        if (i >= 1 && i < 5) db.CheckOne(&expected, table, param, buf, options);
        const auto &actual = *batch.sequences[i];
        assert(actual.identity == expected.identity && actual.distance == expected.distance &&
               actual.cluster_id == expected.cluster_id &&
               std::equal(actual.coverage, actual.coverage + 4, expected.coverage));
    }

    // Every omitted posting must be irrelevant even with repeated words,
    // a discarded prefix, or a collision in the direct-mapped cache.
    table.Clear();
    Sequence rows[24];
    for (int i = 0; i < 24; ++i) {
        rows[i].Resize(240);
        for (int j = 0; j < 240; ++j) rows[i].data[j] = rng() % (1 + i % 5);
        buf.EncodeWords(&rows[i], 5, false);
        table.AddWordCounts(236, buf.word_encodes, buf.word_encodes_no, i);
        table.sequences.push_back(&rows[i]);
    }
    for (auto &row : rows) {
        buf.EncodeWords(&row, 5, false);
        for (int start : {0, 1, 12, 23, 24}) {
            table.CountWords(236, buf.word_encodes, buf.word_encodes_no,
                             buf.lookCounts, buf.indexMapping, false, 0, start);
            int peak = 0;
            for (int j = 0; j < buf.lookCounts.size; ++j)
                peak = max(peak, buf.lookCounts[j].count);
            if (peak) assert(!no_protein_candidate(table, row, start, peak));
        }
    }
    ProteinHit collision{&middle, 24};
    assert(!reuse_protein_hit(collision, table, first, 200));
}

int main()
{
    InitNAA(4);
    options.isEST = true;
    options.NAA = 7;
    WorkingBuffer buf(64, 65536, options);
    WordTable table(7, NAA7);
    std::mt19937 rng(1729);
    Sequence query, rep;
    for (int trial = 0; trial < 64; ++trial) {
        query.Resize(trial == 62 ? 16383 : 32 + rng() % 512);
        rep.Resize(trial >= 62 ? 65535 : 512 + rng() % 512);
        for (int i = 0; i < query.size; ++i)
            query.data[i] = trial == 0 ? 5 : trial == 1 ? 0 : rng() % 4;
        for (int i = 0; i < rep.size; ++i)
            rep.data[i] = trial == 1 ? 0 : rng() % 4;
        if (trial % 3 == 0) query.data[7] = rep.data[12] = 4;
        if (trial % 4 == 0) query.data[query.size - 1] = rep.data[0] = 5;

        const int n = query.size - 6;
        Vector<int> words(n);
        Vector<INTs> copies(n);
        int skipped = encode_seven(query.data, query.size, words.data(), copies.data());
        assert(skipped == buf.EncodeWords(&query, 7, true));
        assert(std::equal(words.begin(), words.end(), buf.word_encodes.begin()));
        assert(std::equal(copies.begin(), copies.end(), buf.word_encodes_no.begin()));

        // Compare the rejection bound with exhaustive multiset intersection.
        vector<int> totals(trial);
        for (int i = skipped; i < n; i += copies[i]) {
            const auto &row = table.indexCounts[words[i]];
            for (int j = 0; j < row.size; ++j)
                totals[row.items[j].index] += min(int(copies[i]), row.items[j].count);
        }
        int peak = trial ? *std::max_element(totals.begin(), totals.end()) : 0;
        for (int required : {1, max(1, peak), peak + 1, n / 2, n}) {
            bool rejected = no_candidate(table, n, words.data(), copies.data(),
                                         required, buf.indexMapping.items, buf.lookCounts.items);
            assert(!rejected || peak < required);
            for (int i = 0; i < trial; ++i) assert(buf.indexMapping[i] == 0);
        }
        table.AddWordCounts(n, words, copies, trial, true);
        table.sequences.push_back(nullptr);

        buf.ComputeAAP2(query.data, query.size);
        int sum, left, center, right;
        diag_test_aapn_est(4, rep.data, query.size, rep.size, buf, sum,
                           20, left, center, right, query.size / 2);
        const int size = query.size + rep.size - 1;
        vector<int> counts(buf.diag_score.begin(), buf.diag_score.begin() + size);
        vector<int> weights(buf.diag_score2.begin(), buf.diag_score2.begin() + size);
        auto positions = index_positions<true>(rep.data, rep.size);
        score_diagonals<true>(positions, buf, query.size, size);
        assert(std::equal(counts.begin(), counts.end(), buf.diag_score.begin()));
        assert(std::equal(weights.begin(), weights.end(), buf.diag_score2.begin()));
    }
    rep.Resize(65536);
    assert(index_positions<true>(rep.data, rep.size).rows.empty());
    table.Clear();
    for (const auto &row : table.indexCounts) assert(row.size == 0);

    // Serial insertion can ignore a rejected prefix, but a newly appended
    // representative must be counted even when it shares a prefix row.
    table.sequences.resize(64);
    Vector<int> repeated(3, 7);
    Vector<INTs> freq(3, 0);
    freq[0] = 3;
    table.AddWordCounts(3, repeated, freq, 0, true);
    table.checked.resize(NAA7);
    table.checked[7] = 1;
    auto rejected = [&] {
        return no_candidate(table, 3, repeated.data(), freq.data(), 3,
                            buf.indexMapping.items, buf.lookCounts.items);
    };
    assert(rejected());
    table.AddWordCounts(3, repeated, freq, 63, true);
    assert(!rejected() && buf.indexMapping[63] == 0);

    InitNAA(MAX_UAA);
    options.isEST = false;
    // Compare the shortcut with the original traceback for single- and
    // wider-band identical proteins, including ambiguous residues.
    int shortcuts[2] = {};
    for (int n = 2; n <= 512; ++n) {
        query.Resize(n);
        rep.Resize(n);
        for (int i = 0; i < n; ++i)
            query.data[i] = rep.data[i] = rng() % (n % 3 ? MAX_UAA : 20);
        if (n % 3) rep.data[n / 2] = rng() % MAX_UAA;
        if (n % 5 == 0) rep.data[n - 1] = 0;
        int hits, expected, score, length, info[5], actual[5];
        float distance, original;
        for (int band : {0, min(10, n - 1)}) {
            if (!diagonal_protein_hit(query.data, rep.data, n, band == 0, mat,
                                      hits, distance, actual)) continue;
            ++shortcuts[band != 0];
            assert(local_band_align(query.data, rep.data, n, n, mat, score, expected,
                                    length, original, info, -band, 0, band, buf) == OK_FUNC);
            assert(hits == expected && distance == original &&
                   std::equal(info, info + 5, actual));
        }
    }
    for (int count : shortcuts) assert(count > 0 && count < 511);
    options.NAA = 2;
    WordTable protein(2, NAA2);
    for (int trial = 0; trial < 40; ++trial) {
        vector<int> original(128 + rng() % 2000);
        for (int &key : original) key = rng() % NAA5;
        original[0] = original[1] = NAA5 - 1;
        vector<int> sorted(original.size()), backup = original;
        sort_five(sorted.data(), backup.data(), original.size());
        std::sort(original.begin(), original.end());
        assert(sorted == original);

        query.Resize(trial == 39 ? 16383 : 21 + rng() % 500);
        rep.Resize(trial == 39 ? 65535 : 512 + rng() % 512);
        for (int i = 0; i < query.size; ++i) query.data[i] = rng() % MAX_UAA;
        for (int i = 0; i < rep.size; ++i) rep.data[i] = rng() % MAX_UAA;
        buf.ComputeAAP(query.data, query.size);
        int sum, left, center, right;
        diag_test_aapn(MAX_UAA, rep.data, query.size, rep.size, buf, sum,
                       20, left, center, right, query.size / 2);
        const int size = query.size + rep.size - 1;
        vector<int> counts(buf.diag_score.begin(), buf.diag_score.begin() + size);
        vector<int> weights(buf.diag_score2.begin(), buf.diag_score2.begin() + size);
        auto positions = index_positions<false>(rep.data, rep.size);
        score_diagonals<false>(positions, buf, query.size, size);
        assert(std::equal(counts.begin(), counts.end(), buf.diag_score.begin()));
        assert(std::equal(weights.begin(), weights.end(), buf.diag_score2.begin()));
    }

    // The first eligible length is inclusive; retain first-encounter order.
    Sequence longer, equal, shorter;
    longer.Resize(307);
    equal.Resize(306);
    shorter.Resize(300);
    protein.sequences.assign({&longer, &equal, &shorter});
    Vector<int> words(2);
    words[0] = 1;
    words[1] = 2;
    Vector<INTs> copies(2, 1);
    protein.AddWordCounts(2, words, copies, 0);
    copies[0] = 0;
    protein.AddWordCounts(2, words, copies, 1);
    copies[0] = 1;
    protein.AddWordCounts(2, words, copies, 2);
    protein.CountWords(2, words, copies, buf.lookCounts, buf.indexMapping,
                       false, 1, first_eligible(protein, 306));
    assert(buf.lookCounts.size == 2 && buf.lookCounts[0].index == 2 &&
           buf.lookCounts[0].count == 2 && buf.lookCounts[1].index == 1);
    protein.Clear();
    assert(!protein.indexCounts[1].size && !protein.indexCounts[2].size);
    test_protein_repeats(buf, rng);
}
