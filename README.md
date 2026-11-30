# haploStack

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24464214.svg)](https://doi.org/10.5281/zenodo.24464214)

**R package for haplotype block analysis and stacking simulation in diploid crop breeding programmes.**

Developed for the GRDC Barley Phase 2 project at the University of Queensland.
Generalised for use with any biparental or multiparental diploid breeding programme.

This branch, `release-0.8`, is the 0.8 maintenance line (current version
**0.8.10**). The newest series is on
[`main`](https://github.com/CCS-voidBird/haploStack). What changed in each
version: [`docs/CHANGELOG.md`](docs/CHANGELOG.md) and the
[release pages](https://github.com/CCS-voidBird/haploStack/releases).

---

## Installation

haploStack is a source package with C++ kernels, so installing it needs a
compiler: [Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows,
Xcode Command Line Tools on macOS, `build-essential` (or your distribution's
equivalent) on Linux.

```r
# From GitHub, at the 0.8.10 tag (installs the required packages too)
install.packages("remotes")
remotes::install_github("CCS-voidBird/haploStack@haploStack-0.8.10")

# Or from the release tarball (install the required packages first, see below)
install.packages(
  "https://github.com/CCS-voidBird/haploStack/releases/download/haploStack-0.8.10/haploStack_0.8.10.tar.gz",
  repos = NULL, type = "source")

library(haploStack)
```

---

## Dependencies

R ≥ 4.1.0.

**Required** (from CRAN): `data.table`, `dplyr`, `ggplot2`, `tidyr`,
`reshape2`, `stringr`, `magrittr`, `Rcpp`.

```r
install.packages(c("data.table", "dplyr", "ggplot2", "tidyr",
                   "reshape2", "stringr", "magrittr", "Rcpp"))
```

**Optional**, each needed only for the feature it names:

| Package | Used for |
|---|---|
| `HapSelect` | Local LD blocks when you have no block map (`hapS_ld_blocks()`, the default resolver). GitHub only: `remotes::install_github("wrshf7/HapSelect")` |
| `SelectionTools` | The experimental LD resolver (`st_ld_blocks()`, `st_ld_blocks_files()`) |
| `genomicSimulation` | Linkage-aware crossing in `run_stacking_simulation()` |
| `rrBLUP`, `BGLR` | Marker effects and GEBVs from phenotypes (`fit_genomic_prediction()`) |
| `circlize` | Circos plots (`plot_meta_circos()`) |
| `cowplot` | Combined trajectory plots |
| `vcfR` | Reading VCF files |
| `future`, `future.apply` | Parallel catalogue and simulation runs |

---

## Quick start

A complete run on simulated data, from genotypes to a crossing plan:

```r
library(haploStack)

# 1. Simulate a small dataset (markers in rows, samples in columns)
geno_mat  <- sim_geno_matrix(n_samples = 10, n_markers = 20, encoding = "nucleotide")
map_df    <- sim_map_data(rownames(geno_mat))
block_map <- sim_block_map(map_df, block_size = 4)
effect_df <- sim_effect_df(rownames(geno_mat), alleles = c("A", "T"))

# 2. Assemble a GenoMeta: genotypes (samples in rows), map and blocks in one container
meta <- build_geno_meta(t(geno_mat), map_df, blocks = block_map)

# 3. Local GEBVs per block and sample
gebv_mat <- compute_profile_localgebv(meta, effect_df)

# 4. Select parents (optimal haplotype selection, greedy engine)
parents <- ohs_selection(gebv_mat, n_parents = 6, method = "Greedy")

# 5. Design crosses
crosses <- make_cross_design(parents, method = "all_pairs", n_offspring = 4)

# 6. Visualise
plot_haplotype_alignment(meta, show_block_labels = TRUE)
```

`GenoMeta` is the central object: it carries the genotype array, the map, the
block assignments, the sample table and, optionally, the marker effects. With
your own data, read a PLINK PED/MAP pair with `read_plink_ped()` and supply
the blocks as a block map (`read_plink_ped(block_file =)`,
`build_geno_meta(blocks =)` or `attach_block_info()`).

Where to go next:

- `run_stacking_simulation()` simulates breeding cycles of haplotype stacking
  under the `TS`, `OHS` and `GBS` selection schemes;
  [`vignettes/selection_grid.md`](vignettes/selection_grid.md) lists which
  selection settings combine
- [`docs/geno_meta_structure.md`](docs/geno_meta_structure.md): the `GenoMeta`
  reference
- [`vignettes/`](vignettes): worked examples for the catalogue and the
  stacking simulation

---

## Citation

If you use haploStack, please cite the Zenodo archive. This DOI always
resolves to the latest archived version:

> Chen C (2026). *haploStack: Haplotype Block Analysis and Stacking Simulation
> for Genomic Breeding*. Zenodo. <https://doi.org/10.5281/zenodo.24464214>

To cite the exact version you ran, use that version's own DOI, listed under
"Versions" on the Zenodo record. GitHub's "Cite this repository" button reads
the same details from [`CITATION.cff`](CITATION.cff).

Licence: MIT (see [`LICENSE`](LICENSE)).
