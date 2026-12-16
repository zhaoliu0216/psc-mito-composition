# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Robustness of the audit across adjustment variants, plus a random-gene-set null
suppressPackageStartupMessages({library(nnls); library(Seurat); library(Matrix)})
set.seed(20261210)
RD <- RESULTS
OP <- OPRG_FILE
E  <- RAW_INPUT
T4 <- T4_FILE
oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
IMM <- c("PTPRC","CD3E","CD68","CD14","CD79A","LYZ","AIF1","ITGAM")
zs <- function(x) { z <- as.matrix(x); s <- apply(z,1,sd); s[s==0|is.na(s)] <- NA; (z-rowMeans(z))/s }
auc1 <- function(y, s) as.numeric(pROC::roc(y, s, quiet=TRUE, direction="<")$auc)

obj <- readRDS(file.path(RD,"psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct)>=50]
X <- GetAssayData(obj, assay="RNA", layer="data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct==k, drop=FALSE]))
spec <- sapply(colnames(sig), function(k) sig[,k]-apply(sig[,setdiff(colnames(sig),k),drop=FALSE],1,max))
markers <- unique(unlist(lapply(colnames(sig), function(k) names(sort(spec[,k],decreasing=TRUE))[1:60])))

frac_of <- function(M) {
  gm <- intersect(markers, rownames(M))
  S <- t(scale(t(sig[gm,]))); S[is.na(S)] <- 0
  B <- t(scale(t(M[gm,])));  B[is.na(B)] <- 0
  fr <- sapply(seq_len(ncol(B)), function(j){a<-nnls(S,B[,j])$x; a/sum(a)})
  rownames(fr) <- colnames(S); as.numeric(fr["Hepatocyte",])
}

variants <- function(M, lab, hep_override = NULL) {
  hep <- if (is.null(hep_override)) frac_of(M) else hep_override
  imm <- colMeans(zs(M[intersect(IMM, rownames(M)), , drop=FALSE]), na.rm=TRUE)
  sc  <- colMeans(zs(M[intersect(oprg, rownames(M)), , drop=FALSE]), na.rm=TRUE)
  pv  <- function(v) wilcox.test(v[lab==1], v[lab==0])$p.value
  out <- c(
    raw        = pv(sc),
    adj_hep    = pv(residuals(lm(sc ~ hep))),
    adj_hepimm = pv(residuals(lm(sc ~ hep + imm))),
    rank_adj   = pv(residuals(lm(rank(sc) ~ rank(hep) + rank(imm)))))
  out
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
M1 <- rs[, kp]; lab1 <- as.integer(grp[kp]=="Primary sclerosing cholangitis")
v1 <- variants(M1, lab1)
t4 <- read.csv(T4, row.names=1)
h4 <- setNames(t4$Hepatocyte, rownames(t4))[colnames(M1)]
v1b <- variants(M1, lab1, hep_override=h4)
rows[["g1"]] <- data.frame(cohort="GSE159676", t(v1), t4_hep_published=t(v1b)["adj_hepimm"])

## GSE26566
gm <- read.csv(file.path(RD,"GSE26566_expr.csv"), check.names=FALSE, row.names=1)
M2 <- log2(pmax(as.matrix(gm),1))
mt <- read.csv(file.path(RD,"GSE26566_meta.csv"), row.names=1)
gr <- setNames(as.character(mt$group), rownames(mt))[colnames(M2)]
kp2 <- gr %in% c("CCA","Surrounding")
rows[["g2"]] <- data.frame(cohort="GSE26566", t(variants(M2[,kp2], as.integer(gr[kp2]=="CCA"))), t4_hep_published=NA)

## GSE303271
cnt <- read.delim(gzfile(GSE303271_COUNTS),
                  header=TRUE, row.names=1, check.names=FALSE)
cpm <- t(t(as.matrix(cnt))/colSums(cnt))*1e6
g3 <- read.csv(file.path(RD,"GSE303271_groups.csv"), stringsAsFactors=FALSE)
lab3 <- as.integer(setNames(g3$group, g3$sample)[colnames(cpm)]=="PSC")
rows[["g3"]] <- data.frame(cohort="GSE303271", t(variants(log2(cpm+1), lab3)), t4_hep_published=NA)

R <- do.call(rbind, rows); rownames(R) <- NULL
print(R, row.names=FALSE, digits=3)
write.csv(R, file.path(RD,"U17_robustness_variants.csv"), row.names=FALSE)

## random-gene-set null for GSE26566 (largest cohort, binary contrast)
set.seed(1)
allg <- rownames(M2)
hep2 <- frac_of(M2[, kp2]); imm2 <- colMeans(zs(M2[intersect(IMM, rownames(M2)), kp2, drop = FALSE]), na.rm = TRUE)
lab2 <- as.integer(gr[kp2] == "CCA")
pnull <- replicate(200, {
  rg <- sample(allg, length(intersect(oprg, allg)))
  sc <- colMeans(zs(M2[rg, kp2, drop = FALSE]), na.rm = TRUE)
  r <- residuals(lm(sc ~ hep2 + imm2))
  wilcox.test(r[lab2 == 1], r[lab2 == 0])$p.value
})
obs <- R$adj_hepimm[R$cohort == "GSE26566"]
cat("\nRandom-set null: median P =", signif(median(pnull),3),
    "| fraction P<0.05 =", round(mean(pnull<0.05),3),
    "| observed P =", signif(obs,3), "\n")
write.csv(data.frame(p_random=pnull), file.path(RD,"U17_random_null.csv"), row.names=FALSE)
