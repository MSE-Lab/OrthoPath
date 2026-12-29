# OrthoPath

[![CI](https://github.com/larryivan/OrthoPath/actions/workflows/ci.yml/badge.svg)](https://github.com/larryivan/OrthoPath/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/larryivan/OrthoPath?label=release)](https://github.com/larryivan/OrthoPath/releases)
[![Rust](https://img.shields.io/badge/rust-2024%20edition-orange?logo=rust)](https://www.rust-lang.org/)
[![GPU](https://img.shields.io/badge/GPU-CUDA%20%7C%20wgpu-76b900)](#quick-start)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)

Fast, standalone orthology inference in Rust. Given multi-species protein FASTA files, OrthoPath infers both species-disjoint 1:1 ortholog paths (`ortholog_paths.tsv`) and root-level orthogroups (`orthogroups.tsv`) in a single run.

![OrthoPath overview](docs/assets/overview.svg)

Everything runs inside one compiled binary, with sequence indexing, SIMD Smith-Waterman alignment, species distance estimation, and orthology inference built in. On Linux and macOS, an optional `--gpu` flag offloads Smith-Waterman refinement to CUDA or wgpu while CPU threads process longer proteins in parallel.

## Quick start

### Install

Linux and macOS (auto-detects architecture and installs the latest prebuilt binary with optional `--gpu` support to `~/.local/bin`):

```bash
curl -fsSL https://raw.githubusercontent.com/larryivan/OrthoPath/main/install.sh | sh
```

Windows, or manual download for any platform: grab the matching archive from [GitHub Releases](https://github.com/larryivan/OrthoPath/releases/latest).

With Cargo (Rust 1.85+, requires `cmake` and `libclang-dev` on Linux):

```bash
cargo install --git https://github.com/larryivan/OrthoPath --locked
# Add --features gpu for CUDA / Metal / Vulkan acceleration
cargo install --git https://github.com/larryivan/OrthoPath --locked --features gpu
```

From a local clone:

```bash
git clone https://github.com/larryivan/OrthoPath.git
cd OrthoPath
cargo build --release
```

### Run the included example

A 12-species Saccharomycetaceae yeast dataset (64,710 proteins across 6 pre-WGD and 6 post-WGD species, 17.8 MB) is included under [`example/proteomes`](example/README.md):

```bash
orthopath -i example/proteomes -o example_out -v
```

Typical output on an 8-core Apple M1 Pro with `--gpu` (~25 s, 200 MiB peak RSS; ~15 s on an NVIDIA L4):

```text
OrthoPath v0.1.0, default, 8 threads
  Input    example/proteomes
[1/4] Load proteomes: 12 species, 64,710 proteins (0.20s)
[2/4] Build graph: 855,410 edges, 4,346 components (24.24s)
[3/4] Solve paths: 6,415 paths, 5,333 orthogroups (0.13s)
[4/4] Write outputs: 6 files (0.04s)

  Orthogroups    5,333, 3,809 core, 2,878 single-copy
  Assigned       94.9%, 61,439 / 64,710 proteins
```

## How it works

```mermaid
flowchart LR
    A["Protein FASTA\n.gz / .bz2 / .xz / .zst"] --> B["Similarity graph\nMurphy-12 + SIMD/GPU SW"]
    B --> C["RBH scaling &\nspecies distances"]
    C --> D["Duplication witness\n4-node + outgroup shield"]
    D --> E["1:1 Ortholog paths\nMST + bipartite matching"]
    E --> F["ortholog_paths.tsv\npath_seqs/P*.faa"]
    E --> G["Depth-aware reassembly\n& singleton attachment"]
    G --> H["orthogroups.tsv"]
    E --> I["Duplication expansion\n& positive RBH"]
    I --> J["ortholog_pairs.tsv"]
```

1. Build a similarity graph from Murphy-12 spaced seeds (`1110111`) and two-pass SIMD (or hybrid GPU) Smith-Waterman alignment, then normalize edge weights by length, dual coverage, and species-pair RBH medians. Species distances $d(A, B)$ are estimated directly from those medians.
2. Score duplication evidence on each edge using third-species four-node comparisons, shielded by single-copy outgroups and soft root-depth bounds so post-root duplications (such as whole-genome duplications) stay intact while ancient pre-root bridges are attenuated.
3. Extract species-disjoint 1:1 ortholog paths by growing along a Prim MST over species distances, solving exact sparse maximum-weight bipartite matchings, and running coordinate-ascent sweeps to convergence.
4. Reassemble root-level orthogroups by attaching unassigned singletons and merging tributary paths with a cohesion threshold that tightens as the evolutionary span of species overlap grows.

Full derivations and parameter details are in [docs/ALGORITHM_DESIGN.md](docs/ALGORITHM_DESIGN.md).

## Presets and common options

| Mode | Flag | Seed and cutoff | Rescue | Typical use |
|---|---|---|---|---|
| Default | (none) | Murphy-12 `1110111`, $J \ge 0.012$ | Adaptive | General proteomes |
| Fast | `--fast` | Murphy-12 `111010111`, $J \ge 0.015$ | Off | Very large datasets |
| Sensitive | `--sensitive` | Murphy-12 `1110111`, $J \ge 0.008$ | Adaptive | Distant homologs and QfO benchmarks |
| Strict pairwise | `--strict-pairwise` | Inherits preset | Inherits preset | High-precision 1:1 pairwise orthology |

Common commands:

```bash
# Directory of per-species FASTA files (.faa/.fa/.fasta/.pep, supports .gz/.bz2/.xz/.zst)
orthopath -i proteomes/ -o results/ -t 16

# Enable hybrid CPU + GPU alignment (requires --features gpu build)
orthopath -i proteomes/ -o results/ --gpu

# Save aligned edges once and reuse them when tuning downstream parameters
orthopath -i proteomes/ -o run1/ --save-edges
orthopath -i proteomes/ --edges run1/edges.bin -o run2/ --min-ratio 0.16

# Custom seed Jaccard candidate threshold (overrides preset cutoff, e.g. 0.006 for distant prokaryotes)
orthopath -i proteomes/ -o results/ --min-jaccard 0.006

# Import external DIAMOND or MMseqs2 BLAST6 tabular hits
orthopath -i proteomes/ --edges diamond.tsv -o results/

# Export per-path unaligned FASTA files for phylogenomics and pairwise orthologs
orthopath -i proteomes/ -o results/ --write-fasta --emit-pairs
```

Run `orthopath -h` for the short option list or `orthopath --help` for all flags.

### Advanced thresholds

The defaults match the standard pipeline. Use the same FASTA files in the same order when reusing a binary edge cache.

| Option | Default | Effect |
|---|---:|---|
| `--max-postings` | 2000 | Mask seeds found in more than this many proteins (at least 2). |
| `--max-pair-evalue` | 1e-8 | Positive intrinsic pairwise E-value cutoff for SW and imported hits. |
| `--min-coverage` | 0.35 | Require this fraction of at least one protein to be aligned (0–1). |
| `--two-hop-top-k` | 40 | Neighbors per hub in two-hop rescue (at least 2). |
| `--min-norm-weight` | 0.15 | Minimum normalized edge weight after rescue (0 disables the cutoff). |
| `--alpha` | 0.70 | Symmetry and reverse-dominance threshold for single-copy outgroups (0–1). |
| `--root-floor` | 0.75 | Relative depth for shallow witnesses and peer outgroups (0–1). |
| `--shallow-scale` | 0.15 | Multiplier on the decay rate for shallow witnesses (0–1). |
| `--max-sweeps` | 15 | Maximum path refinement sweeps (0 skips refinement). |
| `--depth-pow` | 4 | Positive exponent for the depth-dependent merge threshold. |

```bash
# Rebuild from FASTA when changing candidate generation, SW filters or rescue
orthopath -i proteomes/ -o run1/ --max-postings 4000 --two-hop-top-k 20 --save-edges

# Keep the graph input fixed when testing downstream settings
orthopath -i proteomes/ -o run2/ --edges run1/edges.bin --min-norm-weight 0.20 --depth-pow 6
```

With `--edges`, E-value and coverage filters can only remove existing hits. A full run also applies them before rescue, so changing either cutoff requires a fresh run for an end-to-end comparison. BLAST6 and cached DIAMOND TSV input retain their separate file E-value filter of 1e-3. The `--strict-pairwise` mode bypasses outgroup protection and group merging.

## Output files

By default, OrthoPath writes three tab-separated files to `-o <DIR>`:

- `orthogroups.tsv`: OrthoFinder-compatible root-level orthogroups.
- `ortholog_paths.tsv`: species-disjoint 1:1 paths with parent `Orthogroup` and `Num_Seqs` (species occupancy count).
- `species_distances.tsv`: pairwise species distance matrix induced from RBH medians.

In the yeast example, the WGD ohnolog pair `GPD1` (`YDL022W`) and `GPD2` (`YOL059W`) stays together in one root orthogroup while splitting cleanly into two 1:1 paths:

`ortholog_paths.tsv` (subset of species columns):

| Path | Orthogroup | Num_Seqs | Eremothecium_gossypii | Kluyveromyces_lactis | Saccharomyces_cerevisiae | Saccharomyces_uvarum |
|---|---|---:|---|---|---|---|
| `P0000427` | `OG0000124` | 12 | `ADR311C` | `KLLA0C04004g` | `YDL022W` | `Suva_4.226` |
| `P0000428` | `OG0000124` | 6 | | | `YOL059W` | `Suva_15.106` |

`orthogroups.tsv` places both `YDL022W` and `YOL059W` in the same `OG0000124` row, so path membership nests strictly inside orthogroup membership.

Optional outputs are enabled with `--emit-pairs` (`ortholog_pairs.tsv`), `--write-fasta` (`path_seqs/P*.faa`), `--save-edges` (`edges.bin`), and `--json` (`ogs.json`, `run_stats.json`).

## License

MIT. See [LICENSE](LICENSE).
