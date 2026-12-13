# Yeast WGD Example Dataset (12 Complete Proteomes)

This directory contains 12 complete Saccharomycetaceae yeast proteomes (64,710 proteins, 17.8 MB as `.faa.gz`) spanning the ~100 Mya fungal whole-genome duplication (WGD), taken from the Yeast Gene Order Browser (YGOB v7, August 2012; Byrne & Wolfe, *Genome Research* 2005).

## Species Included

Six pre-WGD lineages (ancestral single-copy state) and six post-WGD lineages (retaining duplicated ohnolog pairs and lineage-specific gene losses):

| Species | Clade | Proteins | File |
|---|---|---:|---|
| *Eremothecium gossypii* | Pre-WGD | 4,742 | `Eremothecium_gossypii.faa.gz` |
| *Kluyveromyces lactis* | Pre-WGD | 5,120 | `Kluyveromyces_lactis.faa.gz` |
| *Lachancea kluyveri* | Pre-WGD | 5,392 | `Lachancea_kluyveri.faa.gz` |
| *Lachancea thermotolerans* | Pre-WGD | 5,158 | `Lachancea_thermotolerans.faa.gz` |
| *Torulaspora delbrueckii* | Pre-WGD | 4,972 | `Torulaspora_delbrueckii.faa.gz` |
| *Zygosaccharomyces rouxii* | Pre-WGD | 5,039 | `Zygosaccharomyces_rouxii.faa.gz` |
| *Saccharomyces cerevisiae* | Post-WGD | 5,606 | `Saccharomyces_cerevisiae.faa.gz` |
| *Saccharomyces mikatae* | Post-WGD | 6,384 | `Saccharomyces_mikatae.faa.gz` |
| *Saccharomyces uvarum* | Post-WGD | 5,915 | `Saccharomyces_uvarum.faa.gz` |
| *Candida glabrata* | Post-WGD | 5,224 | `Candida_glabrata.faa.gz` |
| *Naumovozyma castellii* | Post-WGD | 5,648 | `Naumovozyma_castellii.faa.gz` |
| *Vanderwaltozyma polyspora* | Post-WGD | 5,510 | `Vanderwaltozyma_polyspora.faa.gz` |

## Running the Example

From the repository root:

```bash
cargo build --release
./target/release/orthopath -i example/proteomes -o example_out -v
```

For a quicker run (longer spaced seed, skips SW rescue):

```bash
./target/release/orthopath -i example/proteomes -o example_out_fast --fast
```

On an 8-core laptop, the default run finishes in about 1 minute (around 15 to 25 seconds on a 16-core server) using ~380 MiB peak RSS:

- **Assigned proteins**: 61,026 / 64,710 (94.3%; *S. cerevisiae* 99.4%)
- **Orthogroups**: 5,347 total, 3,750 present in all 12 species, 2,836 strictly single-copy across all 12 species
- **Ortholog paths**: 6,433 species-disjoint paths linked to their parent orthogroups

## Real Biology Visible in the Outputs

### 1. Retained WGD ohnologs in the per-species summary (`-v`)

In the per-species table printed under `-v`, every pre-WGD species has nearly a 1:1 ratio of assigned proteins to orthogroups (for example, *E. gossypii* 4,427 / 4,352 = 1.02; *K. lactis* 4,693 / 4,571 = 1.03), whereas every post-WGD species carries ~10 to 20% more proteins per orthogroup (*S. cerevisiae* 5,575 / 4,836 = 1.15; *S. mikatae* 5,851 / 4,871 = 1.20) from retained WGD duplicates.

### 2. Two-layer WGD decomposition (`orthogroups.tsv` vs `ortholog_paths.tsv`)

Post-WGD ohnolog pairs stay united in a single root orthogroup in `orthogroups.tsv`, while `ortholog_paths.tsv` splits each ohnolog lineage into its own 1-gene-per-species path:

| Family (*S. cerevisiae* ohnologs) | Orthogroup | Copy counts (6 pre-WGD / 6 post-WGD) | Ortholog paths |
|---|---|---|---|
| `GPD1` (`YDL022W`) / `GPD2` (`YOL059W`) | `OG0000126` | 1,1,1,1,1,1 / 2,2,2,2,2,2 | `P0000439` (12/12 sp) + `P0000440` (6/6 post-WGD sp) |
| `CDC19` (`YAL038W`) / `PYK2` (`YOR347C`) | `OG0000269` | 1,1,1,1,1,1 / 2,2,2,2,2,1 | `P0000738` (12/12 sp) + `P0000739` (5 post-WGD sp) |
| `HXK1` (`YFR053C`) / `HXK2` (`YGL253W`) | `OG0000228` | 1,1,1,1,1,1 / 2,2,2,2,2,1 | `P0000653` (12/12 sp) + `P0000654` (5 post-WGD sp) |
| `HSP82` (`YPL240C`) / `HSC82` (`YMR186W`) | `OG0000571` | 1,1,1,1,1,1 / 1,1,2,2,2,1 | `P0001350` (12/12 sp) + `P0001351` (3 *Saccharomyces* sp) |

Inspect any of these families directly:

```bash
grep -E '^(Orthogroup|OG0000126|OG0000269)\b' example_out/orthogroups.tsv
grep -E '^(Path|P0000439|P0000440|P0000738|P0000739)\b' example_out/ortholog_paths.tsv
```

### 3. Self-induced species distances (`species_distances.tsv`)

Without any species tree input, `species_distances.tsv` recovers the evolutionary spacing from *S. cerevisiae*: *S. mikatae* (0.116) and *S. uvarum* (0.157) are closest, followed by the deeper WGD and pre-WGD yeasts (0.566 to 0.673), down to *K. lactis* (0.720) and *E. gossypii* (0.757).

## Citation

Byrne KP, Wolfe KH. *The Yeast Gene Order Browser: combining curated homology and syntenic context reveals gene fate in polyploid species.* Genome Research. 2005;15(10):1456-1461.
