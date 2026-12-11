# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Composition-adjusted analysis in GSE26566: does the pathway score still separate
# tumour from surrounding liver once hepatocyte content is accounted for?
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(nnls); library(pROC)})
set.seed(20261210)
RD <- RESULTS
OP <- OPRG_FILE

## reference: 8-donor atlas with marker selection (same as script 23)
obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct) >= 50]
X <- GetAssayData(obj, assay="RNA", layer="data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct==k, drop=FALSE]))
spec <- sapply(colnames(sig), function(k) sig[,k] - apply(sig[, setdiff(colnames(sig),k), drop=FALSE], 1, max))
markers <- unique(unlist(lapply(colnames(sig), function(k) names(sort(spec[,k], decreasing=TRUE))[1:60])))

## GSE26566
g <- read.csv(file.path(RD,"GSE26566_expr.csv"), check.names=FALSE, row.names=1)
m <- log2(pmax(as.matrix(g),1))
mt <- read.csv(file.path(RD,"GSE26566_meta.csv"), row.names=1)
grp <- setNames(as.character(mt$group), rownames(mt))[colnames(m)]
sel <- grp %in% c("CCA","Surrounding"); m <- m[,sel]; grp <- grp[sel]
y <- as.integer(grp=="CCA")

gm <- intersect(markers, rownames(m)); cat("markers in bulk:", length(gm), "\n")
S <- sig[gm,]; B <- m[gm,]
S <- t(scale(t(S))); S[is.na(S)] <- 0
B <- t(scale(t(B))); B[is.na(B)] <- 0
frac <- sapply(seq_len(ncol(B)), function(j) { a <- nnls(S, B[,j])$x; a/sum(a) })
colnames(frac) <- colnames(B); rownames(frac) <- colnames(S)
hep <- frac["Hepatocyte", ]

oprg <- unique(trimws(read.csv(OP, stringsAsFactors=FALSE)[[1]]))
kk <- intersect(oprg, rownames(m))
sp <- colMeans(t(scale(t(m[kk,]))), na.rm=TRUE)

auc <- function(y, s) as.numeric(roc(y, s, quiet=TRUE, direction="<")$auc)
a_raw <- auc(y, sp)
cat("rho pathway vs hepatocyte fraction:", round(cor(sp, hep, method="spearman"),3), "\n")
cat("hepatocyte fraction CCA vs surrounding: median",
    round(median(hep[y==1]),3), "vs", round(median(hep[y==0]),3),
    " P=", signif(wilcox.test(hep[y==1], hep[y==0])$p.value,3), "\n")

## residual adjustment (linear)
res <- residuals(lm(sp ~ hep))
a_res <- auc(y, res)
## logistic adjustment
fit <- glm(y ~ sp + hep, family=binomial)
or_adj <- exp(coef(fit)[2]); p_adj <- summary(fit)$coefficients[2,4]
a_adj <- auc(y, fitted(fit))

out <- data.frame(
  metric=c("AUC_pathway_raw","rho_path_vs_hep","AUC_residual","AUC_adjusted_model",
           "OR_pathway_adjusted","p_pathway_adjusted"),
  value=round(c(a_raw, cor(sp,hep,method="spearman"), a_res, a_adj, or_adj, p_adj),4))
print(out)
write.csv(out, file.path(RD,"U9_GSE26566_composition_adjusted.csv"), row.names=FALSE)
write.csv(data.frame(sample=colnames(m), hep_frac=round(hep,3), pathway=round(sp,3)),
          file.path(RD,"U9_GSE26566_fractions.csv"), row.names=FALSE)
