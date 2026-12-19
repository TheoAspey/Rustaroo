# Rustaroo

Rustaroo builds a bacterial pangenome from GFF annotations. It clusters genes,
cleans the gene-family graph, searches for missing genes, and writes a reference
sequence for each family.

## Run

The [v1.2.7 release](https://github.com/TheoAspey/Rustaroo/releases/tag/v1.2.7)
image is Linux/amd64 and includes CD-HIT and MAFFT:

```bash
docker run --rm ghcr.io/theoaspey/rustaroo:1.2.7 --version

docker run --rm -v "$PWD":/data ghcr.io/theoaspey/rustaroo:1.2.7 \
  -i genome1.gff genome2.gff \
  -o results \
  --clean-mode strict \
  --threads 8 \
  --skip-core-aln
```

Cleaning modes are `strict`, `moderate`, and `sensitive`. Core alignments are
on by default. `--skip-core-aln` omits them. `--minimal` keeps the log, the
reference FASTA, and the presence/absence table. `--mut-code` also writes
`mutation_codes.tsv`.

A linear multipart CDS in GFF3 is joined in translation order and searched as
one gene.

## Build

Install stable Rust and CD-HIT. Install MAFFT or PRANK if you want alignments.
A Cargo build uses the `cd-hit`, `cd-hit-est`, and `mafft` executables on `PATH`.
The container builds CD-HIT 4.8.1 itself and applies the word-index patch in
[docker/cdhit](docker/cdhit/).

```bash
cargo build --release
cargo test --lib --test test_network --test test_cleaning_reference
```

## Citation and license

Tonkin-Hill et al. *Genome Biology* 21, 180 (2020).
<https://doi.org/10.1186/s13059-020-02090-4>

Rustaroo is MIT licensed. See [LICENSE](LICENSE). Reference-selection code
includes its own license notice. The bundled CD-HIT executables and
[their modifications](docker/cdhit/) are GPL-2.0-or-later.
