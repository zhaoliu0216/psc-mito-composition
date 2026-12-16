# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Pseudo-bulk simulation: does composition adjustment recover an injected biological effect?
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
set.seed(20261211)
RD <- RESULTS
OP <- OPRG_FILE

obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype
keep <- names(table(ct))[table(ct) >= 50]
obj <- subset(obj, cells = colnames(obj)[ct %in% keep]); ct <- obj$celltype
Cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
oprg <- intersect(unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]])), rownames(Cnt))
IMM <- intersect(c("PTPRC","CD3E","CD68","CD14","CD79A","LYZ","AIF1","ITGAM"), rownames(Cnt))
effector <- ct %in% c("Cholangiocyte", "HSC")
hep_cells <- which(ct == "Hepatocyte")
oth_cells <- which(ct != "Hepatocyte")
cat("cells:", ncol(Cnt), " hepatocytes:", length(hep_cells), " effectors:", sum(effector), "\n")

lib <- Matrix::colSums(Cnt)                       # per-cell library size
need <- unique(c(oprg, IMM))
Sub <- as.matrix(Cnt[need, , drop = FALSE])
oprg_i <- match(oprg, need); imm_i <- match(IMM, need)

N_SAMPLE <- 120; N_CELL <- 1500; N_COHORT <- 60
zs <- function(v) { s <- sd(v); if (s == 0) rep(0, length(v)) else (v - mean(v)) / s }

run_cohort <- function(fold) {
  frac <- runif(N_SAMPLE, 0.05, 0.60)
  lab  <- rep(c(0, 1), each = N_SAMPLE / 2)[sample(N_SAMPLE)]
  mat <- matrix(0, length(need), N_SAMPLE)
  for (j in seq_len(N_SAMPLE)) {
    n_hep <- round(frac[j] * N_CELL)
    idx <- c(sample(hep_cells, n_hep),
             sample(oth_cells, N_CELL - n_hep))
    tot <- sum(lib[idx])
    cols <- Sub[, idx, drop = FALSE]
    if (lab[j] == 1) {
      eff <- which(effector[idx])
      if (length(eff)) {
        cols[oprg_i, eff] <- cols[oprg_i, eff] * fold
        tot <- tot + sum(cols[oprg_i, eff]) - sum(Sub[oprg_i, idx[eff]])
      }
    }
    mat[, j] <- rowSums(cols)
    mat[, j] <- mat[, j] / tot * 1e6
  }
  E <- log2(mat + 1)
  zf <- function(M) { M <- M[apply(M, 1, sd) > 0, , drop = FALSE]; t(scale(t(M))) }
  sc  <- colMeans(zf(E[oprg_i, , drop = FALSE]), na.rm = TRUE)
  imm <- colMeans(zf(E[imm_i, , drop = FALSE]), na.rm = TRUE)
  adj <- residuals(lm(sc ~ frac + imm))
  auc <- function(y, s) as.numeric(pROC::roc(y, s, quiet = TRUE, direction = "<")$auc)
  c(auc_raw = auc(lab, sc), auc_adj = auc(lab, adj),
    auc_comp_raw = auc(as.integer(frac > median(frac)), sc),
    auc_comp_adj = auc(as.integer(frac > median(frac)), adj),
    p_raw = wilcox.test(sc[lab == 1], sc[lab == 0])$p.value,
    p_adj = wilcox.test(adj[lab == 1], adj[lab == 0])$p.value)
}

res <- list()
for (fold in c(1.5, 1.2, 1.0)) {
  cat("fold =", fold, "...\n")
  out <- replicate(N_COHORT, run_cohort(fold))
  df <- data.frame(fold = fold, t(out))
  res[[as.character(fold)]] <- df
}
R <- do.call(rbind, res)
write.csv(R, file.path(RD, "U16_simulation.csv"), row.names = FALSE)

summ <- function(d) data.frame(
  fold = d$fold[1], n_cohort = nrow(d),
  AUC_effect_raw = round(median(d$auc_raw), 3),
  AUC_effect_adj = round(median(d$auc_adj), 3),
  power_raw = round(mean(d$p_raw < 0.05), 2),
  power_adj = round(mean(d$p_adj < 0.05), 2),
  AUC_comp_raw = round(median(d$auc_comp_raw), 3),
  AUC_comp_adj = round(median(d$auc_comp_adj), 3))
S <- do.call(rbind, lapply(split(R, R$fold), summ))
print(S, row.names = FALSE)
write.csv(S, file.path(RD, "U16_simulation_summary.csv"), row.names = FALSE)
