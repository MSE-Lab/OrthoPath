# OrthoPath

Tree-free, zero-MCL orthology path and orthogroup inference written in Rust (Edition 2024).

## Overview

OrthoPath infers both 1-gene-per-species ortholog paths (`ortholog_paths.tsv`) and complete root-level orthogroups (`orthogroups.tsv`) directly from multi-species protein FASTA files, with **no external DIAMOND, no external MCL, no species tree input, and no gene-tree reconstruction**:

1. **Built-in Graph Construction**: Murphy-12 reduced-alphabet spaced-seed indexing (`1110111`, weight 6, span 7, target-blocked streaming bitmap/rank CSR postings; optional `-k 5|6` exact 20-letter k-mers) paired with two-pass hybrid scan/striped SIMD Smith-Waterman alignment (`libparasail-sys`, 16-bit with 32-bit retry on saturation) and deduplicated adaptive intra-component rescue ($n \le 300$ full all-pairs, $n > 300$ bounded 2-hop).
2. **Stage 1 — Anchor-Free Distances & Pre-Root 4-Point Witness**: Length and dual-coverage normalization, species-pair RBH median normalization, taxon-invariant self-alignment-anchored species distances $d(A, B)$, and discrete 4-point duplication witness reweighting with balanced single-copy outgroup protection, same-depth peer-outgroup override, and soft root-depth floor (preserving post-root duplicates such as vertebrate 2R WGD and yeast WGD while suppressing ancient pre-root cross-OG edges).
3. **Stage 2 — `SeqGrow_MST` + Sparse Hungarian Sweep**: Prim MST species ordering from $d(A, B)$, exact zero-dummy-column sparse Dijkstra maximum-weight bipartite matching, followed by multi-species coordinate-ascent sweeps to convergence. Matching scales each cross-species Witness weight by the product of the two raw scores relative to each endpoint’s best hit in the opposite species. Same-species edges are excluded from matching. Species ordering and group merging retain the original Witness weights.
4. **Stage 3 — Depth-Aware Tributary Reassembly**: Reattaches recent lineage duplicates and merges post-root tributary paths using frozen geometric-mean internal path cohesion and smooth duplication-depth scaling ($\rho = \min(\operatorname{span}(A), \operatorname{span}(B))/d_{\max}$), keeping path–orthogroup membership 100% consistent.

## Quick Start

A 12-species complete yeast proteome dataset spanning the fungal whole-genome duplication (64,710 proteins, 17.8 MB `.faa.gz`, sourced from YGOB v7) is included under [`example/proteomes`](example/README.md):

```bash
cargo build --release
./target/release/orthopath -i example/proteomes -o example_out -v
```

See [`example/README.md`](example/README.md) for expected summary statistics and verified WGD ohnolog examples (`GPD1`/`GPD2`, `CDC19`/`PYK2`, `HXK1`/`HXK2`) you can inspect in the outputs.

## Usage

Use `orthopath -h` for a quick start or `orthopath --help` for all options.
Progress and summaries go to stderr. Use `-v` for candidate counts, output files
and per-species statistics, or `-q` for errors only. Redirected logs omit animations
and use plain text by default.

```bash
# Build release binary (add `--features gpu` for optional hybrid CUDA/wgpu acceleration)
cargo build --release

# Standard run on a directory of per-species FASTA files (.faa/.fa/.fasta/.pep, supports .gz/.bz2/.xz/.zst)
orthopath -i proteomes/ -o results/

# Multi-file glob input with 24 threads
orthopath -i data/*.faa.gz -o results/ -t 24

# Lower the Jaccard cutoff from 0.012 to 0.008
orthopath -i proteomes/ -o sensitive/ --sensitive

# Fast mode for very large datasets (weight-7 spaced seed 111010111, skip SW rescue)
orthopath -i proteomes/ -o results/ --fast

# Cluster directly from external DIAMOND/MMseqs2 BLAST6 TSV or cached edges.bin
orthopath -i proteomes/ --edges diamond.tsv -o results/

# Strict pairwise orthology mode (e.g., SwissTree / QfO benchmarks)
orthopath -i all_proteins.faa --strict-pairwise -o results/
```

### Candidate sensitivity

The default Murphy-12 spaced seed `1110111` uses a minimum Jaccard of `0.012`. With this seed, `--sensitive` lowers the cutoff to `0.008`. With exact `-k 5|6`, it lowers the cutoff from `0.01` to `0.0025`. The `--fast` mode uses the longer seed `111010111` at `0.015` and skips intra-component SW rescue.

Use `--sensitive` with built-in SW refinement. It conflicts with `--fast`, `--no-refine`, and `--edges`. To reuse a sensitive run, save the edges with `--save-edges` and pass the resulting `edges.bin` to `--edges` alone with the same input order.

## Outputs

By default, `orthopath` writes three clean files into `-o <DIR>`:

- `orthogroups.tsv`: OrthoFinder-compatible root-level orthogroups.
- `ortholog_paths.tsv`: Species-disjoint ortholog paths with `Num_Seqs` occupancy count and parent `Orthogroup` link.
- `species_distances.tsv`: Self-induced species distance matrix derived from RBH medians.

With `--emit-pairs`, `ortholog_pairs.tsv` combines same-path pairs, positive reciprocal best hits (including ties), and co-orthologs. A copy *u* of path member *p* can pair with *v* on that path when the positive raw score *s(u,p)* is at least both *s(p,v)* and the best raw score from *u* to the species of *v*. The output weight is the Witness weight of the direct edge, or zero if it is missing. Pair output does not change group membership.

Optional flags: `--write-fasta`, `--emit-pairs`, `--save-edges`, `--json`.
