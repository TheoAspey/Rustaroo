# Rustaroo

Rustaroo is a Rust pipeline for pangenome analysis. It processes GFF annotations,
builds and cleans a gene-family graph, searches for missing genes, selects family
reference sequences, and can generate alignments.

## Build and run

Run the [Rustaroo v1.2.3 release](https://github.com/TheoAspey/Rustaroo/releases/tag/v1.2.3)
container (Linux/amd64) with CD-HIT and MAFFT included:

```bash
docker run --rm ghcr.io/theoaspey/rustaroo:1.2.3 --version
```

For a local build, install stable Rust and CD-HIT. Install MAFFT or PRANK if you want alignments.
The Docker image builds CD-HIT 4.8.1 with portable `-O3` flags and applies
the [word-index patch](docker/cdhit/) to both `cd-hit` and `cd-hit-est`.
The build runs differential tests before installing the executables. The image
includes the upstream source, modifications, tests and license in `/usr/src/cd-hit`.
Standalone Cargo builds use the executables available on `PATH`.

```bash
cargo build --release
cargo test --lib --test test_network --test test_cleaning_reference

./target/release/rustaroo \
  -i genome1.gff genome2.gff \
  -o results \
  --clean-mode strict \
  --threads 8 \
  --skip-core-aln
```

Cleaning modes are `strict`, `moderate`, and `sensitive`. Core alignments are
enabled by default; use `--skip-core-aln` to omit them.

For a linear multipart CDS in GFF3, Rustaroo joins the segments sharing its ID
in translation order and uses the feature's full span as one missing-gene search anchor.

## Performance

v1.1.3 writes the same output as v1.1.0, plus `struct_presence_absence.Rtab`.
That file is written after the pipeline is timed, so the times below are the
v1.1.1 runs. `--mut-code` is off unless requested, so these runs do not write
mutation codes. On these six cohorts, every other file in the output archive
matched the v1.1.0 archive except `rustaroo.log`.

Times are pipeline wall time at 32 threads on Anatra `lifesci` (dual AMD EPYC
9684X), with `--clean-mode strict --remove-invalid-genes --skip-core-aln`.
Panaroo 1.8.1 and Rustaroo 1.1.0 are the published runs. Rustaroo 1.1.3 is the
same cohorts. A speedup is the baseline wall time divided by the new wall time.

| Species | Genomes | Panaroo 1.8.1 (s) | Rustaroo 1.1.0 (s) | Rustaroo 1.1.3 (s) | 1.1.0 over Panaroo | 1.1.3 over Panaroo | 1.1.3 over 1.1.0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *K. pneumoniae* | 500 | 855.38 | 319.06 | 259.9 | 2.68× | 3.29× | 1.23× |
| *K. pneumoniae* | 1,015 | 2,662.15 | 568.31 | 478.4 | 4.68× | 5.56× | 1.19× |
| *K. pneumoniae* | 3,000 | 22,884.59 | 2,284.32 | 2,095.3 | 10.02× | 10.92× | 1.09× |
| *P. aeruginosa* | 500 | 1,541.50 | 495.58 | 452.2 | 3.11× | 3.41× | 1.10× |
| *P. aeruginosa* | 1,015 | 2,293.07 | 899.45 | 704.4 | 2.55× | 3.26× | 1.28× |
| *P. aeruginosa* | 3,000 | 14,036.67 | 2,635.33 | 2,122.4 | 5.33× | 6.61× | 1.24× |

| Species | Genomes | Files compared | Identical | Differences |
| --- | ---: | ---: | ---: | ---: |
| *K. pneumoniae* | 500 | 1,512 | 1,512 | 0 |
| *K. pneumoniae* | 1,015 | 3,057 | 3,057 | 0 |
| *K. pneumoniae* | 3,000 | 9,012 | 9,012 | 0 |
| *P. aeruginosa* | 500 | 1,512 | 1,512 | 0 |
| *P. aeruginosa* | 1,015 | 3,057 | 3,057 | 0 |
| *P. aeruginosa* | 3,000 | 9,012 | 9,012 | 0 |

### v1.2.0 benchmark and compatibility

On 100 *E. coli* assemblies at 14 threads, the v1.2.0 candidate took
**179.578 s** versus **196.012 s** for v1.1.9 (8.4% less time). The four
graph stages together took **2.670 s** versus **21.095 s** (7.90× faster).
These measurements do not establish performance on 10,000 genomes.

Family cleaning uses numeric similarity links. Centroids owned exclusively
by the same node share a key; shared centroids keep separate keys. Each search
still connects only the nodes in its own neighbourhood. Sparse 64-bit masks
count genome overlaps. Split decisions are cached by ordered node pair and
invalidated when a merge changes either endpoint or its incident edges. Paralog
walks share ordered adjacency and look up targets by node slot. Independent
walks within a group run in bounded parallel batches, with results applied in
reference order. Deeper neighbourhoods can also be clustered in parallel.
If an earlier merge retires a node in a pending neighbourhood, the search is
repeated on the current graph. Conflict resolution and graph mutations remain
serial. `--verbose` reports repeat searches, parallel walks and refinding
cache contention. The alignment cache still uses a 256 MiB budget.

This comparison uses a **different** cohort from the v1.1.9 development runs
below. The baseline had 483,941 genes, 83,634 initial nodes and 111,025 edges.
Each timing is the median of three fresh runs in the v1.1.9 container with
the corresponding binaries and `--clean-mode strict --remove-invalid-genes --skip-core-aln`.
All 12 CD-HIT passes ran without replay. Combined times are medians of per-run sums.

| Stage | v1.1.9 (s) | Before parallel batches (s) | Graph build, v1.1.9 CD-HIT (s) | v1.2.0 candidate (s) | Speedup vs v1.1.9 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Initial clustering and input combination | 23.715 | 24.251 | 24.818 | 22.489 | 1.05× |
| Paralog context collapse | 2.554 | 1.817 | 0.763 | 0.707 | 3.61× |
| DNA family collapse | 1.764 | 0.497 | 0.529 | 0.528 | 3.34× |
| Protein family collapse | 8.679 | 0.942 | 1.020 | 0.991 | 8.76× |
| Post-refinding family collapse | 8.120 | 0.585 | 0.428 | 0.416 | 19.52× |
| Three family passes combined | 18.563 | 2.032 | 1.901 | 1.963 | 9.46× |
| All four graph stages combined | 21.095 | 3.849 | 2.639 | 2.670 | 7.90× |
| Full pipeline | 196.012 | 182.652 | 184.507 | 179.578 | 1.09× |

Median sampled peak RSS for Rustaroo and its CD-HIT child was 1.756 GiB for
v1.1.9 and 1.754 GiB for the v1.2.0 candidate.

**CD-HIT alignment fast path.** The bundled CD-HIT 4.8.1 patch bypasses
traceback for qualifying equal-length protein comparisons. Other comparisons
use the original alignment routine. The three full-pipeline runs with this
fast path took 181.223, 179.578 and 179.508 s, a median 2.7% shorter than
the graph build with the v1.1.9 CD-HIT binary.

**Output compatibility.** Fresh runs are not guaranteed to be byte-identical.
In one of the three runs, **1 of 483,941 protein assignments** used a different
representative (0.00021%); 3 of 313 output files differed. After matching
nodes by their sequence memberships, final family memberships and graph edges
were unchanged. The presence/absence tables, reference FASTA and summary
statistics matched byte for byte. The other two runs matched all 313 baseline
files. Multithreaded v1.1.9 CD-HIT also varies between runs, so this comparison
does not isolate the shortcut from scheduling effects.

**Graph optimization reproducibility.** With the original CD-HIT binary, two
fresh graph-development runs matched all 313 saved v1.1.9 files. The remaining
run differed in 11 files but matched a separate unmodified v1.1.9 control byte
for byte. In two additional comparisons using [verified replay](#optional-cd-hit-replay-for-repeated-analyses)
to hold clustering decisions fixed, all 313 files matched the corresponding
unmodified release in each comparison.

### 100 E. coli genomes, 14 threads

The earlier v1.1.9 benchmarks on 100 RefSeq assemblies (489,364 genes, 78,024 initial
nodes, 99,690 edges) used `--clean-mode strict --remove-invalid-genes --skip-core-aln`.
Both runs of the v1.1.9 development build executed all 12 clustering passes without
replay. They averaged **143.699 s**, 2.21× as fast as the original and 24.4%
less time than the previous DNA-only build.

| Run | Pipeline (s) | Peak sampled RSS (GiB) |
| --- | ---: | ---: |
| Original, before scaling changes | 317.988 | 2.181 |
| Portable CD-HIT build, cache disabled | 270.819 | 1.723 |
| Bounded refinding, cache disabled | 248.796 | 1.712 |
| Indexed CD-HIT-EST only, cache disabled | 190.023 | 1.710 |
| Indexed DNA and protein, cache disabled (Docker default) | 144.868 | 1.718 |
| Same image, independent repeat | 142.530 | 1.756 |
| Bounded refinding, all 12 archived clustering decisions replayed | 51.897 | 1.696 |

RSS is the largest simultaneous sum for Rustaroo and CD-HIT sampled every
100 ms. The original RSS came from a rerun of the original image. The current
peaks were 19.5–21.3% below the original but 0.4–2.7% above the DNA-only build.
The replay harness verified inputs before copying archived results; its time
is not a fresh clustering benchmark. These runs do not predict performance at
20,000 genomes.

| Stage (seconds) | Original | DNA-only build | Current | Repeat |
| --- | ---: | ---: | ---: | ---: |
| Initial clustering and input combination | 33.783 | 32.664 | 23.838 | 23.928 |
| Paralog context collapse | 15.934 | 1.547 | 1.605 | 1.497 |
| DNA similarity index | 120.908 | 55.879 | 46.988 | 46.803 |
| DNA family collapse | 1.572 | 0.948 | 0.922 | 0.622 |
| Protein similarity index | 55.125 | 54.617 | 32.205 | 32.089 |
| Protein family collapse | 7.513 | 3.936 | 4.110 | 4.016 |
| Missing-gene refinding | 70.297 | 31.819 | 25.195 | 24.785 |
| Post-refinding family collapse | 7.084 | 2.878 | 3.947 | 2.790 |

**Output comparison.** Both current runs matched **all 313 original result
files (2,626,930,313 bytes)** by path, size and SHA-256, including the initial
clustering memberships. Both refound 8,302 genes. External logs and temporary
family-index files are not part of the result directory.

CD-HIT can end a table early depending on worker timing. The two current runs
had identical representative FASTAs, but 20 temporary DNA assignments and
five protein assignments differed across six `.clstr` files. In a separate
untimed check, the patched executables recomputed assignments using only the
batch boundaries recorded from unpatched CD-HIT. All 11 representative FASTAs
and 11 membership files matched the unpatched run byte for byte. This does
not guarantee identical assignments across independent runs or other inputs.

### What changed

* **Protein clustering:** clear only populated word-table rows, radix-sort
  longer lists of five-residue words and skip representatives outside the
  existing length bound. A perfect global best hit needs no further scoring.
* **DNA clustering:** a rolling histogram orders seven-base words. The search
  probes infrequent words first and rejects only when even matching every
  remaining occurrence cannot reach the required count. During first-match
  insertion, the screen skips postings already ruled out in parallel. If a
  match is still possible, CD-HIT counts candidates in its original order.
* **Both indexes:** active tables store representative positions for DNA and
  the two- and three-residue protein passes. Scoring still visits every
  matching position pair. Long sequences use the original scorer. Neither
  the identity thresholds nor the order of passes changed.
* **Graph cleaning:** paralog searches reuse traversal storage and skip
  unreachable targets while retaining the ordered context fallback. Family
  cleaning processes new merges in creation order, ignoring recycled graph
  slots. Merges remain serial.
* **Refinding:** unambiguous windows use identity and coverage bounds that
  account for terminal insertions and padding. A high-identity screen checks
  disjoint target tiles before alignment. Ambiguous windows retain the full
  search. The in-memory cache verifies exact windows and gives reused entries
  a second chance before eviction.

### Optional CD-HIT replay for repeated analyses

Set `RUSTAROO_CDHIT_CACHE` to a private, persistent directory **outside the
output directory** on both the first and subsequent runs. For example:

```bash
export RUSTAROO_CDHIT_CACHE="$HOME/.cache/rustaroo/cdhit"
```

The first run executes missing passes and stores the representative FASTA
and `.clstr` memberships together. Subsequent runs check SHA-256 digests of
the ordered input and executable, command options (including threads), and
OpenMP environment settings. Both stored files are verified before replay;
a corrupt entry is an error. Per-pass logs distinguish execution from replay.
Entries contain sequence data and are not automatically evicted. Use a
trusted directory, and change directories when changing runtime libraries.
Unset the variable to run every pass independently.

In the fresh bounded run, all representative FASTAs matched the archived
ladder, but two temporary DNA and four temporary protein `.clstr` files
differed. These are not part of the 313 result files. Even an unchanged
14-thread CD-HIT-EST repeat previously differed in three of four DNA passes.
Replay reuses recorded decisions; it is not an independent replicate.

## Results

The output directory includes presence/absence tables, family references,
`reference_report.tsv`, `final_graph.gml`, `struct_presence_absence.Rtab`, and
summary statistics. `--mut-code` also writes `mutation_codes.tsv`. Use
`--minimal` to retain only the log, reference FASTA, and main presence/absence
table, plus `mutation_codes.tsv` when `--mut-code` is set. Output and reference
behavior may differ from other implementations.

## Tests

Run the full suite with `cargo test`. Reference tests may require fixtures set
through `RUSTAROO_REFERENCE_FIXTURE` or `RUSTAROO_REFERENCE_INPUT` and
`RUSTAROO_REFERENCE_OUTPUT`.

## Citation and license

Tonkin-Hill et al. *Genome Biology* 21, 180 (2020).
<https://doi.org/10.1186/s13059-020-02090-4>

Rustaroo is MIT licensed; see [LICENSE](LICENSE). Reference-selection code includes
its own license notice. The bundled CD-HIT executables and [their modifications](docker/cdhit/)
are distributed separately under GPL-2.0-or-later.
