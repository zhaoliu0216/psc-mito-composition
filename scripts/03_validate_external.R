# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# U4a: reproduce external validation (GSE26566, GSE32225) and random-effects meta-analysis
suppressPackageStartupMessages({library(pROC); library(metafor)})
set.seed(20261210)

RD <- RESULTS
FD <- FIGS
G  <- c("COX5A", "PSAP", "THBS1", "COX8A")

load_cohort <- function(name) {
  x <- read.csv(file.path(RD, paste0(name, "_expr.csv")), check.names = FALSE, row.names = 1)
  m <- as.matrix(x); storage.mode(m) <- "double"
  meta <- read.csv(file.path(RD, paste0(name, "_meta.csv")), row.names = 1)
  g <- setNames(as.character(meta$group), rownames(meta))
  list(expr = m, grp = g[colnames(m)])
}

score_within <- function(m, samples, genes = G) {
  z <- t(scale(t(m[genes, samples, drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}

res <- list()

## ---------- GSE26566 ----------
d <- load_cohort("GSE26566")
m <- log2(pmax(d$expr, 1))
keep <- d$grp %in% c("CCA", "Surrounding")
s <- score_within(m, colnames(m)[keep])          # z within 163 (CCA + surrounding)
y <- as.integer(d$grp[names(s)] == "CCA")
r <- roc(y, s, quiet = TRUE, direction = "<")
ci <- as.numeric(ci.auc(r))
res[["GSE26566"]] <- data.frame(cohort = "GSE26566", n_pos = sum(y), n_neg = sum(1 - y),
                                AUC = round(as.numeric(r$auc), 3), lo = round(ci[1], 3), hi = round(ci[3], 3),
                                p = signif(wilcox.test(s[y == 1], s[y == 0])$p.value, 3))

## ---------- GSE32225 ----------
d2 <- load_cohort("GSE32225")
m2 <- log2(pmax(d2$expr, 1))
keep2 <- d2$grp %in% c("ICC", "NormalBileDuct")
s2 <- score_within(m2, colnames(m2)[keep2])
y2 <- as.integer(d2$grp[names(s2)] == "ICC")
r2 <- roc(y2, s2, quiet = TRUE, direction = "<")
ci2 <- as.numeric(ci.auc(r2))
res[["GSE32225"]] <- data.frame(cohort = "GSE32225", n_pos = sum(y2), n_neg = sum(1 - y2),
                                AUC = round(as.numeric(r2$auc), 3), lo = round(ci2[1], 3), hi = round(ci2[3], 3),
                                p = signif(wilcox.test(s2[y2 == 1], s2[y2 == 0])$p.value, 3))

tab <- do.call(rbind, res)
write.csv(tab, file.path(RD, "U4a_external_auc.csv"), row.names = FALSE)

## ---------- random-effects meta-analysis of AUC (logit transform) ----------
logit <- function(a) log(a / (1 - a))
se_logit <- function(a, lo, hi) (logit(hi) - logit(lo)) / (2 * 1.96)
yi <- logit(tab$AUC); sei <- se_logit(tab$AUC, tab$lo, tab$hi)
ma <- rma(yi = yi, sei = sei, method = "DL")
pooled <- plogis(ma$b[1]); lo <- plogis(ma$ci.lb); hi <- plogis(ma$ci.ub)
write.csv(data.frame(k = ma$k, AUC_pooled = round(pooled, 3), lo = round(lo, 3), hi = round(hi, 3),
                     I2 = round(ma$I2, 1), tau2 = round(ma$tau2, 4), p = signif(ma$pval, 3)),
          file.path(RD, "U4a_meta.csv"), row.names = FALSE)

## ---------- figure ----------
pdf(file.path(FD, "U4a_external_ROC_forest.pdf"), width = 7.2, height = 3.4)
par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1), las = 1)
plot(1 - r$specificities, r$sensitivities, type = "l", lwd = 2, col = "#C0392B",
     xlim = c(0,1), ylim = c(0,1), xlab = "1 - Specificity", ylab = "Sensitivity", main = "GSE26566")
lines(1 - r2$specificities, r2$sensitivities, lwd = 2, col = "#2E86C1")
abline(0, 1, lty = 2, col = "grey60")
legend("bottomright", bty = "n", cex = .8,
       legend = c(sprintf("GSE26566 AUC %.3f", tab$AUC[1]), sprintf("GSE32225 AUC %.3f", tab$AUC[2])),
       col = c("#C0392B", "#2E86C1"), lwd = 2)
forest(ma, slab = tab$cohort, xlab = "AUC (logit scale)", main = "Random-effects meta", cex = .8)
dev.off()

cat("=== external AUC ===\n"); print(tab)
cat("=== meta ===\n"); print(read.csv(file.path(RD, "U4a_meta.csv")))
