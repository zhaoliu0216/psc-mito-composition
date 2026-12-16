# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# GSE303271: independent pediatric autoimmune liver disease cohort (64 biopsies; 17 PSC, 30 AIH, 17 ASC)
# Question: does the bulk OXPHOS score track hepatocyte content outside GSE159676?
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(nnls)})
set.seed(20261210)
RD  <- RESULTS
OP  <- OPRG_FILE
CNT <- GSE303271_COUNTS

cnt <- read.delim(gzfile(CNT), header = TRUE, row.names = 1, check.names = FALSE)
cat("counts dim:", dim(cnt), "\n")
gmeta <- read.csv(file.path(RD, "GSE303271_groups.csv"), stringsAsFactors = FALSE)
g <- setNames(gmeta$group, gmeta$sample)[colnames(cnt)]
stopifnot(!any(is.na(g)))
cat("groups:", table(g), "\n")

# log2 CPM
cpm <- t(t(as.matrix(cnt)) / colSums(cnt)) * 1e6
lc  <- log2(cpm + 1)

oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
kk <- intersect(oprg, rownames(lc))
cat("OPRGs detected:", length(kk), "/", length(oprg), "\n")
sc <- colMeans(t(scale(t(lc[kk, ]))))

# deconvolution with the 8-donor PSC atlas (same marker rule as the main analysis)
obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct) >= 50]
X <- GetAssayData(obj, assay = "RNA", layer = "data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct == k, drop = FALSE]))
spec <- sapply(colnames(sig), function(k) sig[, k] - apply(sig[, setdiff(colnames(sig), k), drop = FALSE], 1, max))
markers <- unique(unlist(lapply(colnames(sig), function(k) names(sort(spec[, k], decreasing = TRUE))[1:60])))

gm <- intersect(markers, rownames(lc))
cat("markers detected:", length(gm), "\n")
S <- t(scale(t(sig[gm, ]))); S[is.na(S)] <- 0
B <- t(scale(t(lc[gm, ])));  B[is.na(B)] <- 0
frac <- sapply(seq_len(ncol(B)), function(j) { a <- nnls(S, B[, j])$x; a / sum(a) })
colnames(frac) <- colnames(B); rownames(frac) <- colnames(S)
hep <- frac["Hepatocyte", ]

cat("\n=== OXPHOS score versus hepatocyte fraction (GSE303271) ===\n")
cat("rho all 64:", round(cor(sc, hep, method = "spearman"), 3), "\n")
for (k in c("PSC", "AIH", "ASC")) {
  idx <- g == k
  cat(sprintf("  %s (n=%d): rho = %.3f\n", k, sum(idx), cor(sc[idx], hep[idx], method = "spearman")))
}
cat("\n=== PSC versus AIH/ASC ===\n")
a <- sc[g == "PSC"]; b <- sc[g != "PSC"]
cat("median score PSC", round(median(a), 3), "vs other", round(median(b), 3),
    " P =", signif(wilcox.test(a, b)$p.value, 3), "\n")
ha <- hep[g == "PSC"]; hb <- hep[g != "PSC"]
cat("median hepatocyte PSC", round(median(ha), 3), "vs other", round(median(hb), 3),
    " P =", signif(wilcox.test(ha, hb)$p.value, 3), "\n")
fit <- lm(sc ~ hep + I(g == "PSC"))
cat("score ~ hepatocyte + PSC: hepatocyte beta", round(coef(fit)[2], 3),
    " P =", signif(summary(fit)$coefficients[2, 4], 3),
    "| PSC beta", round(coef(fit)[3], 3), " P =", signif(summary(fit)$coefficients[3, 4], 3), "\n")

out <- data.frame(sample = colnames(cnt), group = g, hep_frac = round(hep, 3), oxphos = round(sc, 3))
write.csv(out, file.path(RD, "U10_GSE303271_composition.csv"), row.names = FALSE)
cat("\nsaved U10_GSE303271_composition.csv\n")
