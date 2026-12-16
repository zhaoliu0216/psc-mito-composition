# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Unified cross-cohort audit: OXPHOS score versus composition in four public cohorts
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(nnls)})
set.seed(20261210)
RD <- RESULTS
OP <- OPRG_FILE
CNT <- GSE303271_COUNTS

oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct) >= 50]
X <- GetAssayData(obj, assay="RNA", layer="data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct==k, drop=FALSE]))
spec <- sapply(colnames(sig), function(k) sig[,k] - apply(sig[, setdiff(colnames(sig),k), drop=FALSE], 1, max))
markers <- unique(unlist(lapply(colnames(sig), function(k) names(sort(spec[,k], decreasing=TRUE))[1:60])))
IMM <- c("PTPRC","CD3E","CD68","CD14","CD79A","LYZ","AIF1","ITGAM")

zs <- function(x) { z <- as.matrix(x); s <- apply(z,1,sd); s[s==0|is.na(s)] <- NA; (z-rowMeans(z))/s }

audit_one <- function(M, label, context) {
  kk <- intersect(oprg, rownames(M)); gm <- intersect(markers, rownames(M))
  sc <- colMeans(zs(M[kk, ]), na.rm = TRUE)
  S <- t(scale(t(sig[gm,]))); S[is.na(S)] <- 0
  B <- t(scale(t(M[gm,])));  B[is.na(B)] <- 0
  fr <- sapply(seq_len(ncol(B)), function(j) { a <- nnls(S, B[,j])$x; a/sum(a) })
  rownames(fr) <- colnames(S); colnames(fr) <- colnames(B)
  hep <- as.numeric(fr["Hepatocyte", ])
  ig <- intersect(IMM, rownames(M))
  imm <- if (length(ig) >= 4) colMeans(zs(M[ig, ]), na.rm = TRUE) else rep(NA, ncol(M))
  data.frame(cohort = label, context = context, n = ncol(M),
             rho_hep = round(cor(sc, hep, method="spearman"), 3),
             p_hep = signif(cor.test(sc, hep, method="spearman")$p.value, 3),
             rho_imm = round(cor(sc, imm, method="spearman"), 3),
             p_imm = signif(cor.test(sc, imm, method="spearman")$p.value, 3),
             hep_iqr = round(IQR(hep), 3))
}

rows <- list()
## discovery cohort lives in the read-only source folder
E <- RAW_INPUT
x <- read.csv(file.path(E, "GSE159676-data.csv"), check.names = FALSE, stringsAsFactors = FALSE)
sym <- x[[1]]; m0 <- as.matrix(x[, -1]); storage.mode(m0) <- "double"
ii <- which(m0 > 100); m0[ii] <- log2(m0[ii]); m0[is.na(m0)] <- 0
rs <- rowsum(m0, group = sym, reorder = TRUE); rs <- rs / as.vector(table(sym)[rownames(rs)])
rows[["GSE159676"]] <- audit_one(rs, "GSE159676", "adult, 6 diseases + normal")
cat("done GSE159676\n")

for (f in c("GSE26566_expr.csv", "GSE32225_expr.csv")) {
  g <- read.csv(file.path(RD, f), check.names = FALSE, row.names = 1)
  M <- as.matrix(g); storage.mode(M) <- "double"
  ctx <- switch(f, "GSE159676_expr.csv" = "adult, 6 diseases + normal",
                   "GSE26566_expr.csv"  = "cholangiocarcinoma + surrounding liver",
                   "GSE32225_expr.csv"  = "cholangiocarcinoma only")
  rows[[f]] <- audit_one(M, sub("_expr.csv", "", f), ctx)
  cat("done", f, "\n")
}

cnt <- read.delim(gzfile(CNT), header=TRUE, row.names=1, check.names=FALSE)
cpm <- t(t(as.matrix(cnt))/colSums(cnt))*1e6
rows[["GSE303271"]] <- audit_one(log2(cpm+1), "GSE303271", "paediatric autoimmune liver disease")
cat("done GSE303271\n")

res <- do.call(rbind, rows)
write.csv(res, file.path(RD, "U14_cross_cohort_audit.csv"), row.names = FALSE)
print(res, row.names = FALSE)
