# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Deconvolution-free adjustment: hepatocyte marker score instead of NNLS fractions
suppressPackageStartupMessages({library(pROC); library(nnls); library(Seurat); library(Matrix)})
set.seed(20261210)
RD <- RESULTS
OP <- OPRG_FILE
E  <- RAW_INPUT
oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
MARK <- c("ALB","APOA1","APOB","TTR","HP","SERPINA1","CYP3A4","F2","ASGR1","APOC3")
IMM  <- c("PTPRC","CD3E","CD68","CD14","CD79A","LYZ","AIF1","ITGAM")
zs <- function(x) { z <- as.matrix(x); s <- apply(z,1,sd); s[s==0|is.na(s)] <- NA; (z-rowMeans(z))/s }
auc1 <- function(y, s) as.numeric(pROC::roc(y, s, quiet=TRUE, direction="<")$auc)

obj <- readRDS(file.path(RD,"psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct)>=50]
X <- GetAssayData(obj, assay="RNA", layer="data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct==k, drop=FALSE]))
spec <- sapply(colnames(sig), function(k) sig[,k]-apply(sig[,setdiff(colnames(sig),k),drop=FALSE],1,max))
markers <- unique(unlist(lapply(colnames(sig), function(k) names(sort(spec[,k],decreasing=TRUE))[1:60])))
nnls_hep <- function(M) {
  gm <- intersect(markers, rownames(M))
  S <- t(scale(t(sig[gm,]))); S[is.na(S)] <- 0
  B <- t(scale(t(M[gm,])));  B[is.na(B)] <- 0
  fr <- sapply(seq_len(ncol(B)), function(j){a<-nnls(S,B[,j])$x; a/sum(a)})
  rownames(fr) <- colnames(S); as.numeric(fr["Hepatocyte",])
}

analyze <- function(M, lab, label) {
  kk <- intersect(oprg, rownames(M)); mk <- intersect(MARK, rownames(M)); ig <- intersect(IMM, rownames(M))
  sc   <- colMeans(zs(M[kk, , drop=FALSE]), na.rm=TRUE)
  mksc <- colMeans(zs(M[mk, , drop=FALSE]), na.rm=TRUE)   # deconvolution-free hepatocyte proxy
  imms <- colMeans(zs(M[ig, , drop=FALSE]), na.rm=TRUE)
  hep  <- nnls_hep(M)
  r_mk <- cor(mksc, hep, method="spearman")
  pv <- function(v) wilcox.test(v[lab==1], v[lab==0])$p.value
  au <- function(v) auc1(lab, v)
  a_raw <- sc; a_mk <- residuals(lm(sc ~ mksc)); a_mk2 <- residuals(lm(sc ~ mksc + imms))
  a_nn <- residuals(lm(sc ~ hep)); a_nn2 <- residuals(lm(sc ~ hep + imms))
  data.frame(cohort = label, n_case = sum(lab==1), n_ctrl = sum(lab==0),
             rho_marker_vs_NNLS = round(r_mk, 3),
             P_raw = signif(pv(a_raw),3),          AUC_raw = round(au(a_raw),3),
             P_marker = signif(pv(a_mk),3),        AUC_marker = round(au(a_mk),3),
             P_markerImm = signif(pv(a_mk2),3),    AUC_markerImm = round(au(a_mk2),3),
             P_NNLS = signif(pv(a_nn),3),          AUC_NNLS = round(au(a_nn),3),
             P_NNLSImm = signif(pv(a_nn2),3),      AUC_NNLSImm = round(au(a_nn2),3))
}

rows <- list()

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
kp <- grp %in% c("Primary sclerosing cholangitis","Liver tissue healthy")
rows[["g1"]] <- analyze(rs[,kp], as.integer(grp[kp]=="Primary sclerosing cholangitis"), "GSE159676 PSC vs normal")

## GSE26566
gm <- read.csv(file.path(RD,"GSE26566_expr.csv"), check.names=FALSE, row.names=1)
M2 <- log2(pmax(as.matrix(gm),1))
mt <- read.csv(file.path(RD,"GSE26566_meta.csv"), row.names=1)
gr <- setNames(as.character(mt$group), rownames(mt))[colnames(M2)]
kp2 <- gr %in% c("CCA","Surrounding")
rows[["g2"]] <- analyze(M2[,kp2], as.integer(gr[kp2]=="CCA"), "GSE26566 CCA vs surrounding")

## GSE303271
cnt <- read.delim(gzfile(GSE303271_COUNTS),
                  header=TRUE, row.names=1, check.names=FALSE)
cpm <- t(t(as.matrix(cnt))/colSums(cnt))*1e6
g3 <- read.csv(file.path(RD,"GSE303271_groups.csv"), stringsAsFactors=FALSE)
lab3 <- as.integer(setNames(g3$group, g3$sample)[colnames(cpm)]=="PSC")
rows[["g3"]] <- analyze(log2(cpm+1), lab3, "GSE303271 PSC vs AIH/ASC")

R <- do.call(rbind, rows); rownames(R) <- NULL
print(R, row.names = FALSE)
write.csv(R, file.path(RD,"U18_deconvolution_free.csv"), row.names = FALSE)
