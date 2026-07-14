# Brassicaceae Reproductive Investment — Research Compendium

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21353084.svg)](https://doi.org/10.5281/zenodo.21353084)

This repository contains the R code and data used in:

> Haghighatnia M, Svitok M, Koch MA, Schmickl R, Lafon Placette C. **Divergent evolutionary trajectories of male and female investment in the Brassicaceae.** *Annals of Botany*, 2025, mcaf176. https://doi.org/10.1093/aob/mcaf176

## Overview

We analysed pollen and ovule number variation across 158 Brassicaceae species using phylogenetic comparative methods, and tested associations between reproductive traits and environmental conditions in a subset of 43 cultivated species. The analyses cover:

- Phylogenetic signal and trait evolution (Blomberg's *K*, Pagel's *λ*, BM/OU/EB model fitting, ancestral state reconstruction)
- Phylogenetically independent contrasts (PICs) between pollen and ovule number
- Effects of mating system and ploidy on pollen and ovule production (ANOVA, PGLS)
- Associations between reproductive traits and environmental variables (GAMMs)

The phylogenetic reconstruction (alignment, IQ-TREE, BEAST dating) is archived separately on OSF: https://doi.org/10.17605/OSF.IO/XMREJ

## Repository structure

```
brassicaceae-reproductive-investment/
├── data/
│   ├── dataset_S1_traits.csv               # 158-species trait, mating system and ploidy data
│   ├── dataset_S2_pollen_environment.csv   # Pollen measurements + environmental variables (195 obs.)
│   ├── dataset_S2_ovule_environment.csv    # Ovule measurements + environmental variables (245 obs.)
│   ├── pruned_tree_main.nexus              # 158-tip dated main tree (ITS + trnL/trnF, BEAST)
│   └── pruned_tree_constrained.nexus       # 158-tip dated constrained tree (Hendriks 2023 backbone)
├── R/
│   ├── 00_geographic_map.R                 # Fig. S1: geographic distribution of sampling localities
│   ├── 01_phylogenetic_signal_trait_evolution.R  # Fig. 1, Fig. S2, Tables S1–S4
│   ├── 02_phylogenetic_independent_contrasts.R   # Figs S3–S4
│   ├── 03_mating_system_ploidy_analysis.R        # Fig. 4, Tables S6–S8
│   └── 04_environmental_gamm.R                   # Figs 2–3, Table S5
├── output/
│   ├── figures/                            # Generated figures (created on first run)
│   └── tables/                             # Generated tables as CSV (created on first run)
├── LICENSE
└── README.md
```

## How to reproduce the analyses

### Requirements

- R ≥ 4.3 (analyses developed and tested on R 4.6.1)
- RStudio (recommended) or any R environment

All required packages are installed automatically when each script is sourced. The main packages used are: `ape`, `phytools`, `geiger`, `nlme`, `car`, `effectsize`, `gamm4`, `mgcv`, `lme4`, `ncf`, `performance`, `ggplot2`, `ggspatial`, `rnaturalearth`, `cowplot`.

### Running the scripts

1. Clone or download this repository
2. Open `brassicaceae-reproductive-investment.Rproj` in RStudio (this sets the working directory automatically), or set your working directory to the project root manually:
   ```r
   setwd("path/to/brassicaceae-reproductive-investment")
   ```
3. Run each script in order:
   ```r
   source("R/00_geographic_map.R")
   source("R/01_phylogenetic_signal_trait_evolution.R")
   source("R/02_phylogenetic_independent_contrasts.R")
   source("R/03_mating_system_ploidy_analysis.R")
   source("R/04_environmental_gamm.R")
   ```

Scripts 00–03 each complete in under a minute. Script 04 (GAMMs) takes several minutes due to the nested random effects structure.

Output figures are saved to `output/figures/` and output tables to `output/tables/`. Both folders are created automatically if they do not exist.

### Notes on reproducibility

- Scripts 01–03 run on both the main tree and the constrained tree automatically; results for both trees are combined in a single output file with a `tree` column.
- Script 03 uses trait-specific Ornstein–Uhlenbeck *α* values for the PGLS correlation structure (*α* = 0.12 for pollen and *α* = 0.04 for ovule on the main tree; *α* = 0.10 and 0.04, respectively, on the constrained tree), derived from the OU model fits in Script 01. Note that the published paper inadvertently used *α* = 0.04 for both traits; the trait-specific values used here give a marginally better fit and do not change any conclusions.
- The GAMM random effects in Script 04 use explicit `interaction()` factors rather than R's `/` nesting operator, which is necessary because individual IDs in Dataset S2 are globally unique strings; both approaches implement the same statistical model.

## Data

Dataset S1 and Dataset S2 correspond to the supplementary datasets described in the paper. Dataset S2 was sourced from the corrected version of Supplementary Dataset II provided by the journal.

Column descriptions for each file are given in the supplementary material of the paper.

## Citation

If you use this code or data, please cite the original paper:

Haghighatnia M, Svitok M, Koch MA, Schmickl R, Lafon Placette C. Divergent evolutionary trajectories of male and female investment in the Brassicaceae. *Annals of Botany*, 2025, mcaf176. https://doi.org/10.1093/aob/mcaf176

The compendium itself is archived on Zenodo and can be cited as:

Haghighatnia M. brassicaceae-reproductive-investment: Research compendium for Haghighatnia et al. 2025. Zenodo, 2025. https://doi.org/10.5281/zenodo.21353084

## Authors

- Mohammadjavad Haghighatnia (Charles University, Prague; Czech Academy of Sciences)
- Marek Svitok (Technical University in Zvolen; University of Life Sciences Prague; Slovak Academy of Sciences)
- Marcus A Koch (Heidelberg University)
- Roswitha Schmickl (Charles University, Prague; Czech Academy of Sciences)
- Clément Lafon Placette (Charles University, Prague)

## License

This code is released under the MIT License. See `LICENSE` for details.
