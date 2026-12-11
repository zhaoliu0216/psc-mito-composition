# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Independent deconvolution check: rebuild the reference from the 8-donor atlas
# with marker-gene selection (CIBERSORT-style), then re-test rho and mediation.
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(nnls)})
set.seed(20261210)
RD <- RESULTS
E  <- RAW_INPUT
OP <- OPRG_FILE
T4 <- T4_FILE

obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct) >= 50]
X <- GetAssayData(obj, assay="RNA", layer="data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct==k, drop=FALSE]))
cat("cell types:", keep, "\n")

## marker selection: top 60 genes per cell type by specificity
spec <- sapply(colnames(sig), function(k) sig[,k] - apply(sig[, setdiff(colnames(sig),k), drop=FALSE], 1, max))
markers <- unique(unlist(lapply(colnames(sig), function(k) {
  v <- spec[,k]; names(sort(v, decreasing=TRUE))[1:60]
})))
cat("marker genes:", length(markers), "\n")

## bulk
x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
ii <- which(m>100); m[ii] <- log2(m[ii]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])
g <- intersect(markers, rownames(rs)); cat("markers in bulk:", length(g), "\n")

S <- sig[g, ]; B <- rs[g, ]
S <- t(scale(t(S))); S[is.na(S)] <- 0
B <- t(scale(t(B))); B[is.na(B)] <- 0
frac <- sapply(seq_len(ncol(B)), function(j) { a <- nnls(S, B[,j])$x; a/sum(a) })
colnames(frac) <- colnames(B); rownames(frac) <- colnames(S)
print(round(frac[,1:3],3))

t4 <- read.csv(T4, row.names=1)
shared <- intersect(rownames(t4), colnames(frac))
cat("corr with T4 hepatocyte:", round(cor(t4[shared,"Hepatocyte"], frac["Hepatocyte",shared], method="spearman"),3), "\n")
cat("corr with T4 macrophage:", round(cor(t4[shared,"Macrophage"], frac["Macrophage",shared], method="spearman"),3), "\n")

## rho of OPRG score with new hepatocyte fraction
oprg <- unique(trimws(read.csv(OP, stringsAsFactors=FALSE)[[1]])); oprg <- oprg[oprg %in% rownames(rs)]
sp <- colMeans(t(scale(t(rs[oprg,]))), na.rm=TRUE)
cat("rho pathway vs new hepatocyte:", round(cor(sp[shared], frac["Hepatocyte",shared], method="spearman"),3), "\n")

## mediation at donor level using the new fractions
lines <- readLines(file.path(E,"GSE159676_series_matrix.txt"), warn=FALSE)
cond <- gsub('"','',strsplit(lines[startsWith(lines,"!Sample_characteristics_ch1")][1],"\t")[[1]][-1])
cond <- gsub("condition: ","",cond)
tab_i <- grep("^!series_matrix_table_begin", lines)[1]+1
gsm <- gsub('"','',strsplit(lines[tab_i],"\t")[[1]][-1]); names(cond) <- gsm
psc <- colnames(rs)[14:25]; ctrl <- colnames(rs)[1:6]
don <- 1:6
sP_d <- sapply(don, function(i) mean(sp[psc[c(i,i+6)]]))
hep_d <- sapply(don, function(i) mean(frac["Hepatocyte", psc[c(i,i+6)]]))
d <- data.frame(y=scale(c(sP_d, sp[ctrl]))[,1], x=c(rep(1,6),rep(0,6)),
                M=scale(c(hep_d, frac["Hepatocyte", ctrl]))[,1])
ct_ <- coef(lm(y~x,d))[2]; cd_ <- coef(lm(y~x+M,d))[2]
cat("total:", round(ct_,3), " direct:", round(cd_,3), " mediated:", round((ct_-cd_)/ct_,3), "\n")
write.csv(data.frame(sample=colnames(frac), t(frac)), file.path(RD,"deconv_8donor_markers.csv"), row.names=FALSE)
