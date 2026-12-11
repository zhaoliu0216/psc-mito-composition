# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Response analyses requested by the review: CI for 0.231, GSE32225 direction,
# composition-adjusted AUC in GSE26566, and an a/b batch check.
suppressPackageStartupMessages({library(pROC)})
set.seed(20261210)
RD <- RESULTS
E  <- RAW_INPUT
OP <- OPRG_FILE

oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))

auc_ci <- function(y, s) {
  r <- roc(y, s, quiet = TRUE, direction = "<")
  ci <- as.numeric(ci.auc(r))
  c(auc = as.numeric(r$auc), lo = ci[1], hi = ci[3])
}

load_cohort <- function(name) {
  x <- read.csv(file.path(RD, paste0(name, "_expr.csv")), check.names = FALSE, row.names = 1)
  m <- as.matrix(x); storage.mode(m) <- "double"
  meta <- read.csv(file.path(RD, paste0(name, "_meta.csv")), row.names = 1)
  list(expr = log2(pmax(m, 1)), grp = setNames(as.character(meta$group), rownames(meta))[colnames(m)])
}

## ---------- GSE26566 ----------
d <- load_cohort("GSE26566"); m <- d$expr; g <- d$grp
sel <- g %in% c("CCA", "Surrounding"); m <- m[, sel]; g <- g[sel]
y <- as.integer(g == "CCA")
kk <- intersect(oprg, rownames(m))
sP <- colMeans(t(scale(t(m[kk, ]))), na.rm = TRUE)
s4 <- colMeans(t(scale(t(m[c("COX5A","PSAP","THBS1","COX8A"), ]))))
ciP <- auc_ci(y, sP); ci4 <- auc_ci(y, s4)

## hepatocyte marker score (composition proxy)
hep_genes <- c("ALB","APOA1","APOB","TTR","SERPINA1","HP","APOC3","FGA")
hg <- intersect(hep_genes, rownames(m))
hep <- colMeans(t(scale(t(m[hg, ]))))
r_hep <- cor(sP, hep, method = "spearman")

## adjusted association: logistic CCA ~ pathway + hepatocyte score
fit0 <- glm(y ~ sP, family = binomial); fit1 <- glm(y ~ sP + hep, family = binomial)
or0 <- exp(coef(fit0)[2]); or1 <- exp(coef(fit1)[2])
p1 <- summary(fit1)$coefficients[2, 4]
## AUC of the adjusted model vs pathway alone
auc_adj <- as.numeric(roc(y, fitted(fit1), quiet = TRUE, direction = "<")$auc)

## ---------- GSE32225 ----------
d2 <- load_cohort("GSE32225"); m2 <- d2$expr; g2 <- d2$grp
y2 <- as.integer(g2 == "ICC")
kk2 <- intersect(oprg, rownames(m2))
sP2 <- colMeans(t(scale(t(m2[kk2, ]))), na.rm = TRUE)
ciP2 <- auc_ci(y2, sP2)

## ---------- a/b batch check (GSE159676) ----------
x <- read.csv(file.path(E, "GSE159676-data.csv"), check.names = FALSE, stringsAsFactors = FALSE)
sym <- x[[1]]; mm <- as.matrix(x[, -1]); storage.mode(mm) <- "double"
ii <- which(mm > 100); mm[ii] <- log2(mm[ii]); mm[is.na(mm)] <- 0
rs <- rowsum(mm, group = sym, reorder = TRUE); rs <- rs / as.vector(table(sym)[rownames(rs)])
psc <- colnames(rs)[14:25]
sub <- rs[, psc]
v <- apply(sub, 1, var); sub <- sub[v > 0, ]
pc <- prcomp(t(sub), scale. = TRUE)
pc1 <- pc$x[, 1]; pc2 <- pc$x[, 2]
a <- pc1[1:6]; b <- pc1[7:12]
p_batch <- wilcox.test(a, b, paired = TRUE)$p.value
p_batch2 <- wilcox.test(pc2[1:6], pc2[7:12], paired = TRUE)$p.value

out <- data.frame(
  metric = c("AUC_pathway_GSE26566","lo","hi",
             "AUC_4gene_GSE26566","lo4","hi4",
             "rho_pathway_vs_hepatocyte_marker",
             "OR_pathway_unadjusted","OR_pathway_adjusted","p_adjusted","AUC_adjusted_model",
             "AUC_pathway_GSE32225","lo2","hi2",
             "PC1_a_vs_b_P","PC2_a_vs_b_P"),
  value = round(c(ciP, ci4, r_hep, or0, or1, p1, auc_adj, ciP2, p_batch, p_batch2), 4))
print(out)
write.csv(out, file.path(RD, "Review_response_analyses.csv"), row.names = FALSE)
