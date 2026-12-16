# psc-mito-reanalysis

Analysis code for:

> **Bulk mitochondrial signatures in liver disease track tissue composition, not mitochondrial
> function: an audit of 421 samples and a reporting standard**

Reproducible pipeline for the manuscript: bulk composition analysis (four cohorts),
single-cell atlas, spatial statistics, ligand-receptor analysis, pseudo-bulk simulation and
the reporting audit.

## Quick start

```bash
# 1. obtain the public data (see data/README.md) into ./data
# 2. run from the repository root
Rscript scripts/24_fig1_fig3_v2.R
Rscript scripts/14_fig2_scrna.R
...
```

Every script starts with `source("config.R")`, which resolves all paths. Set environment
variables `PSC_BASE`, `PSC_DATA`, `PSC_RESULTS`, `PSC_FIGS` to override.

## Requirements

R 4.6.2 with Seurat 6.0.1, Matrix, pROC 1.19.1, metafor 5.2.1, glmnet 5.2,
randomForest 4.7, e1071 1.7, nnls 1.6, ggplot2, patchwork, reshape2, viridis.

## Script map

| Script | Produces | Figure |
|---|---|---|
| 03_validate_external.R | external AUCs, meta-analysis | Fig 1E/F |
| 05_pathway_score.R, 06_composition.R | scores, composition, mediation | Fig 1A–D |
| 09_scrna_qc2.R | single-cell atlas | Fig 2, Fig S2 |
| 14_fig2_scrna.R | Fig 2 assembly | Fig 2 |
| 20_mediation_boot.R | bootstrap mediation (5,000 draws) | Fig 1D |
| 21_geneset_robustness.R, 65_figS5_robustness.R | gene-set definitions | Fig S5, Table S1 |
| 24_fig1_fig3_v2.R | Fig 1 and Fig 3 (incl. random sets) | Fig 1, Fig 3 |
| 26_figS6_selection.R | RF / SVM-RFE / LASSO re-derivation | Fig S4 |
| 29_figS2_qc.R | QC and clustering | Fig S2 |
| 30_figS3_lineage.R | lineage correlation | Fig S3 |
| 37_gse303271_analysis.R | paediatric cohort | Fig 6 |
| 39_tcga_chol_survival.R | TCGA-CHOL survival (null) | text |
| 41_spatial_moran.R, 46_spatial_profiles.R | Moran's I, distance profiles | Fig 4 |
| 42_lr_communication.R, 45_lr_999.R, 55_fig5_data.R | ligand-receptor analysis | Fig 5 |
| 44_cross_cohort_audit.R, 49_adjusted_score.R | four-cohort audit, adjusted score | Fig 6, Fig 7D |
| 50/51_simulation*.R, 52_robustness.R | pseudo-bulk simulation, robustness, null | Fig 7B–F |
| 48_figures_revise.R, 60_fig56_final.R, 53_fig7.R | Fig 4–7 assembly | Fig 4–7 |
| 64_figS1_four_questions.R | study design | Fig S1 |
| 67_figS5_panels.R | per-panel PDFs for Fig S5 | panels/ |
