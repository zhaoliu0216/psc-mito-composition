# psc-mito-reanalysis

Analysis code for:

> **Bulk mitochondrial signatures in primary sclerosing cholangitis measure tissue composition more
> than mitochondrial function**

This repository contains the scripts that generate every number and figure in the manuscript, in the
order in which they are run. A previous pipeline for the original signature construction is archived
separately (GitHub `zhaoliu0216/psc-cca-mito-signature`, Zenodo).

## Quick start

```bash
# 1. obtain the public data (see data/README.md) into ./data
# 2. run from the repository root
Rscript scripts/03_validate_external.R
Rscript scripts/05_pathway_score.R
...
```

Every script starts with `source("config.R")`, which resolves all paths from the repository root.
Override with environment variables `PSC_BASE`, `PSC_DATA`, `PSC_RESULTS`, `PSC_FIGS` if needed.

## Requirements

R 4.6.2 with: Seurat 6.0.1, Matrix, pROC 1.19.1, metafor 5.2.1, glmnet 5.2, randomForest 4.7,
e1071 1.7, nnls 1.6, ggplot2, patchwork, reshape2.

## Script map

| Script | Produces | Used in |
|---|---|---|
| 03_validate_external.R | external AUCs, random-effects meta-analysis | Fig 1E/F, Results 1 |
| 04_donor_level.R | donor-level scores, ICC across repeat biopsies | Results 3 |
| 05_pathway_score.R | OPRG scores, donor-level AUC | Results 1 |
| 06_composition.R | score vs cell-type fractions, mediation | Fig 1A-D |
| 09_scrna_qc2.R | single-cell atlas (QC, clustering, annotation, OXPHOS score) | Fig 2A-C, Fig S2 |
| 10_donor_level_scrna.R | per-donor OXPHOS by lineage, paired tests | Fig 2D |
| 13_spatial.R | per-spot scores, per-section correlations | Fig 4 |
| 14_fig2_scrna.R | Fig 2 assembly | Fig 2 |
| 12_figures.R, 24_fig1_fig3_v2.R | Fig 1 and Fig 3 assembly | Fig 1, Fig 3 |
| 18_panel_generalizability.R, 19_figU6.R | random four-gene sets, Gindin comparison | Fig S5 |
| 20_mediation_boot.R | bootstrap CI for the mediated proportion | Results 1 |
| 21_geneset_robustness.R, 22_figS8.R | KEGG/Reactome robustness | Fig S6, Table S1 |
| 26_figS6_selection.R | RF/SVM-RFE/LASSO re-derivation | Fig S4 |
| 28_gse26566_adjusted.R | composition-adjusted AUC in GSE26566 | Results 1 |
| 29_figS2_qc.R, 30_figS3_lineage.R | QC and lineage-correlation figures | Fig S2, Fig S3 |
| 01_u1_model.R, 15_deconv_8donor.R, 17_review_response.R, 23_deconv_independent.R | sensitivity analyses | text only |
| 25_figS1_design.R | study-design schematic | Fig S1 |

## Notes

- Scripts write to `results/` and `figures/`; both are created automatically.
- `07_scrna_atlas.R` and `08_scrna_fix.R` are the first and second atlas builds, kept for provenance;
  the final atlas used in the paper is produced by `09_scrna_qc2.R`.
- Random seed is set at the top of every script; the figures in the paper were produced with
  R 4.6.2 on Windows.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25087676.svg)](https://doi.org/10.5281/zenodo.25087676)
