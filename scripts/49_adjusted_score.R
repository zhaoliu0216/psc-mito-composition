# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Composition-adjusted OXPHOS score: does the disease contrast survive adjustment?
suppressPackageStartupMessages({library(pROC); library(nnls); library(Seurat); library(Matrix)})
set.seed(20261210)
RD <- RESULTS
OP <- OPRG_FILE
E  <- RAW_INPUT
oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))

obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct) >= 50]
X <- GetAssayData(obj, assay = "RNA", layer = "data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct == k, drop = FALSE]))
spec <- sapply(colnames(sig), function(k) sig[, k] - apply(sig[, setdiff(colnames(sig), k), drop = FALSE], 1, max))
markers <- unique(unlist(lapply(colnames(sig), function(k) names(sort(spec[, k], decreasing = TRUE))[1:60])))
IMM <- c("PTPRC","CD3E","CD68","CD14","CD79A","LYZ","AIF1","ITGAM")
zs <- function(x) { z <- as.matrix(x); s <- apply(z, 1, sd); s[s == 0 | is.na(s)] <- NA; (z - rowMeans(z)) / s }

adjust <- function(M) {
  kk <- intersect(oprg, rownames(M)); gm <- intersect(markers, rownames(M))
  sc <- colMeans(zs(M[kk, ]), na.rm = TRUE)
  S <- t(scale(t(sig[gm, ]))); S[is.na(S)] <- 0
  B <- t(scale(t(M[gm, ])));  B[is.na(B)] <- 0
  fr <- sapply(seq_len(ncol(B)), function(j) { a <- nnls(S, B[, j])$x; a / sum(a) })
  rownames(fr) <- colnames(S); hep <- as.numeric(fr["Hepatocyte", ])
  ig <- intersect(IMM, rownames(M)); imm <- colMeans(zs(M[ig, ]), na.rm = TRUE)
  adj <- residuals(lm(sc ~ hep + imm))
  list(score = sc, hep = hep, imm = imm, adj = adj, n = ncol(M))
}

summ <- function(a, g, label) {
  ra <- a$score[g == "case"]; rb <- a$score[g == "ctrl"]
  aa <- a$adj[g == "case"];   ab <- a$adj[g == "ctrl"]
  p_raw <- wilcox.test(ra, rb)$p.value; p_adj <- wilcox.test(aa, ab)$p.value
  auc_raw <- as.numeric(roc(as.integer(g == "case"), a$score, quiet = TRUE, direction = "<")$auc)
  auc_adj <- as.numeric(roc(as.integer(g == "case"), a$adj,   quiet = TRUE, direction = "<")$auc)
  data.frame(cohort = label,
             n_case = sum(g == "case"), n_ctrl = sum(g == "ctrl"),
             median_raw_case = round(median(ra), 3), median_raw_ctrl = round(median(rb), 3),
             P_raw = signif(p_raw, 3),
             median_adj_case = round(median(aa), 3), median_adj_ctrl = round(median(ab), 3),
             P_adj = signif(p_adj, 3),
             AUC_raw = round(auc_raw, 3), AUC_adj = round(auc_adj, 3))
}

out <- list()

## 1) GSE159676: PSC vs normal
x <- read.csv(file.path(E, "GSE159676-data.csv"), check.names = FALSE, stringsAsFactors = FALSE)
sym <- x[[1]]; m0 <- as.matrix(x[, -1]); storage.mode(m0) <- "double"
ii <- which(m0 > 100); m0[ii] <- log2(m0[ii]); m0[is.na(m0)] <- 0
rs <- rowsum(m0, group = sym, reorder = TRUE); rs <- rs / as.vector(table(sym)[rownames(rs)])
lines <- readLines(file.path(E, "GSE159676_series_matrix.txt"), warn = FALSE)
cond <- gsub("condition: ", "", gsub('"', '', strsplit(lines[startsWith(lines, "!Sample_characteristics_ch1")][1], "\t")[[1]][-1]))
tab_i <- grep("^!series_matrix_table_begin", lines)[1] + 1
gsm <- gsub('"', '', strsplit(lines[tab_i], "\t")[[1]][-1])
grp <- setNames(cond, gsm)[colnames(rs)]
keep2 <- grp %in% c("Primary sclerosing cholangitis", "Liver tissue healthy")
a <- adjust(rs[, keep2]); g <- ifelse(grp[keep2] == "Primary sclerosing cholangitis", "case", "ctrl")
out[["g1"]] <- summ(a, g, "GSE159676 PSC vs normal")

## 2) GSE26566: CCA vs surrounding
gm <- read.csv(file.path(RD, "GSE26566_expr.csv"), check.names = FALSE, row.names = 1)
M2 <- log2(pmax(as.matrix(gm), 1))
mt <- read.csv(file.path(RD, "GSE26566_meta.csv"), row.names = 1)
gr <- setNames(as.character(mt$group), rownames(mt))[colnames(M2)]
kp <- gr %in% c("CCA", "Surrounding")
a2 <- adjust(M2[, kp]); g2 <- ifelse(gr[kp] == "CCA", "case", "ctrl")
out[["g2"]] <- summ(a2, g2, "GSE26566 CCA vs surrounding")

## 3) GSE303271: PSC vs AIH/ASC
cnt <- read.delim(gzfile(GSE303271_COUNTS),
                  header = TRUE, row.names = 1, check.names = FALSE)
cpm <- t(t(as.matrix(cnt)) / colSums(cnt)) * 1e6
gm3 <- read.csv(file.path(RD, "GSE303271_groups.csv"), stringsAsFactors = FALSE)
g3v <- setNames(gm3$group, gm3$sample)[colnames(cpm)]
a3 <- adjust(log2(cpm + 1)); g3 <- ifelse(g3v == "PSC", "case", "ctrl")
out[["g3"]] <- summ(a3, g3, "GSE303271 PSC vs AIH/ASC")

res <- do.call(rbind, out)
print(res, row.names = FALSE)
write.csv(res, file.path(RD, "U15_adjusted_contrasts.csv"), row.names = FALSE)
cat("\nsaved U15_adjusted_contrasts.csv\n")
