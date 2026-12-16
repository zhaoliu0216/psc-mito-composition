# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Per-sample score and composition tables for the Fig 6 scatter panels
suppressPackageStartupMessages({library(nnls); library(Seurat); library(Matrix)})
set.seed(20261210)
RD <- RESULTS
OP <- OPRG_FILE
E  <- RAW_INPUT
oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
zs <- function(x) { z <- as.matrix(x); s <- apply(z,1,sd); s[s==0|is.na(s)] <- NA; (z-rowMeans(z))/s }

obj <- readRDS(file.path(RD,"psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct)>=50]
X <- GetAssayData(obj, assay="RNA", layer="data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct==k, drop=FALSE]))
spec <- sapply(colnames(sig), function(k) sig[,k]-apply(sig[,setdiff(colnames(sig),k),drop=FALSE],1,max))
markers <- unique(unlist(lapply(colnames(sig), function(k) names(sort(spec[,k],decreasing=TRUE))[1:60])))
hep_of <- function(M) {
  gm <- intersect(markers, rownames(M))
  S <- t(scale(t(sig[gm,]))); S[is.na(S)] <- 0
  B <- t(scale(t(M[gm,])));  B[is.na(B)] <- 0
  fr <- sapply(seq_len(ncol(B)), function(j){a<-nnls(S,B[,j])$x; a/sum(a)})
  rownames(fr) <- colnames(S); as.numeric(fr["Hepatocyte",])
}

## GSE159676
x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m0 <- as.matrix(x[,-1]); storage.mode(m0) <- "double"
ii <- which(m0>100); m0[ii] <- log2(m0[ii]); m0[is.na(m0)] <- 0
rs <- rowsum(m0, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])
lines <- readLines(file.path(E,"GSE159676_series_matrix.txt"), warn=FALSE)
cond <- gsub("condition: ","", gsub('"','',strsplit(lines[startsWith(lines,"!Sample_characteristics_ch1")][1],"\t")[[1]][-1]))
ti <- grep("^!series_matrix_table_begin", lines)[1]+1
gsm <- gsub('"','',strsplit(lines[ti],"\t")[[1]][-1])
grp <- setNames(cond, gsm)[colnames(rs)]
sc1 <- colMeans(zs(rs[intersect(oprg, rownames(rs)), ]), na.rm=TRUE)
d1 <- data.frame(cohort="GSE159676", sample=colnames(rs), group=grp,
                 hep=hep_of(rs), score=as.numeric(sc1))
write.csv(d1, file.path(RD,"U20_scatter_GSE159676.csv"), row.names=FALSE)

## GSE32225
g <- read.csv(file.path(RD,"GSE32225_expr.csv"), check.names=FALSE, row.names=1)
M <- as.matrix(g); storage.mode(M) <- "double"
sc2 <- colMeans(zs(M[intersect(oprg, rownames(M)), ]), na.rm=TRUE)
mt <- read.csv(file.path(RD,"GSE32225_meta.csv"), row.names=1)
d2 <- data.frame(cohort="GSE32225", sample=colnames(M),
                 group=as.character(mt[[1]])[match(colnames(M), rownames(mt))],
                 hep=hep_of(M), score=as.numeric(sc2))
write.csv(d2, file.path(RD,"U20_scatter_GSE32225.csv"), row.names=FALSE)
cat("saved scatter tables:", nrow(d1), nrow(d2), "\n")
