# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Re-run NNLS deconvolution against the 8-donor atlas (internal consistency with Fig 2)
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
set.seed(20261210)
RD <- RESULTS
E  <- RAW_INPUT

obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds"))
obj <- JoinLayers(obj)
ct <- obj$celltype
tab <- table(ct)
keep <- names(tab)[tab >= 20]
cat("lineages used:", keep, "\n")
X <- GetAssayData(obj, assay = "RNA", layer = "data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct == k, drop = FALSE]))
cat("signature matrix:", dim(sig), "\n")

## bulk
x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
ii <- which(m>100); m[ii] <- log2(m[ii]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])

g <- intersect(rownames(sig), rownames(rs))
cat("shared genes:", length(g), "\n")
S <- sig[g, ]; B <- rs[g, ]
S <- t(scale(t(S))); S[is.na(S)] <- 0
B <- t(scale(t(B))); B[is.na(B)] <- 0

frac <- sapply(seq_len(ncol(B)), function(j) {
  a <- nnls::nnls(S, B[, j])$x
  a / sum(a)
})
colnames(frac) <- colnames(B); rownames(frac) <- colnames(S)
cat("fractions head:\n"); print(round(frac[, 1:3], 3))
write.csv(t(frac), file.path(RD, "deconv_8donor_atlas.csv"))

## compare with the earlier 33-sample table
old <- read.csv(T4_FILE, row.names=1)
shared <- intersect(rownames(old), colnames(frac))
for (k in c("Hepatocyte","Macrophage","HSC_Fibroblast")) {
  if (k %in% rownames(frac)) {
    o <- old[shared, ifelse(k=="HSC_Fibroblast","HSC_Fibroblast",k)]
    cat(k, "corr old vs new:", round(cor(o, frac[k, shared], method="spearman"), 3), "\n")
  }
}
