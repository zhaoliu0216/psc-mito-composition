# config.R - single place for all paths
# Usage: run every script from the repository root, e.g. Rscript scripts/03_validate_external.R
# You may override the roots with environment variables PSC_BASE / PSC_DATA / PSC_RESULTS / PSC_FIGS.

BASE      <- Sys.getenv("PSC_BASE",    unset = normalizePath("."))
DATA_ROOT <- Sys.getenv("PSC_DATA",    unset = file.path(BASE, "data"))
RESULTS   <- Sys.getenv("PSC_RESULTS", unset = file.path(BASE, "results"))
FIGS      <- Sys.getenv("PSC_FIGS",    unset = file.path(BASE, "figures"))

dir.create(RESULTS, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGS,    showWarnings = FALSE, recursive = TRUE)

## inputs (see data/README.md)
RAW_INPUT    <- file.path(DATA_ROOT, "GSE159676_input")
OPRG_FILE    <- file.path(DATA_ROOT, "OPRGs.csv")
T4_FILE      <- file.path(DATA_ROOT, "T4_deconv_GSE159676.csv")
SCRNA_RAW    <- file.path(DATA_ROOT, "GSE247128_RAW")
VISIUM_DIR   <- file.path(DATA_ROOT, "visium")
GENESETS_DIR <- file.path(DATA_ROOT, "genesets")

## intermediate tables written by earlier scripts and read by later ones
CELLMETA <- file.path(RESULTS, "scrna_cellmeta_qc2.csv")
U6_RAND  <- file.path(RESULTS, "U6_random4_r_distribution.csv")
U6_SETS  <- file.path(RESULTS, "U6_panel_vs_reference_sets.csv")
U8_TABLE <- file.path(RESULTS, "U8_geneset_robustness.csv")
