# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# U1: 4-gene model — honest performance, calibration, DCA, stability
# Input : GSE159676 (PSC 12 vs Control 6) + disease controls (n=33 total)
# Output: 02_结果/*.csv, 03_图/U1_*.pdf

suppressPackageStartupMessages({library(pROC); library(glmnet)})
set.seed(20261209)

E   <- RAW_INPUT
OUT <- BASE
RD  <- file.path(OUT, "02_结果"); FD <- file.path(OUT, "03_图")
dir.create(RD, showWarnings = FALSE, recursive = TRUE)
dir.create(FD, showWarnings = FALSE, recursive = TRUE)

## ---------- load & harmonise ----------
x <- read.csv(file.path(E, "GSE159676-data.csv"), check.names = FALSE, stringsAsFactors = FALSE)
sym <- x[[1]]; m <- as.matrix(x[, -1]); storage.mode(m) <- "double"
idx <- which(m > 100)                          # mixed-scale probes (README)
m[idx] <- log2(m[idx])
m[is.na(m)] <- 0
rs <- rowsum(m, group = sym, reorder = TRUE)
rs <- rs / as.vector(table(sym)[rownames(rs)]) # mean per symbol
grp <- read.csv(file.path(E, "GSE159676-group.csv"), stringsAsFactors = FALSE)
lab <- setNames(grp$group, grp$ID)
sm  <- intersect(grp$ID, colnames(rs)); rs <- rs[, sm]
y   <- as.integer(lab[sm] == "PSC")

G <- c("COX5A", "PSAP", "THBS1", "COX8A")
z <- t(scale(t(rs[G, ])))
score <- colMeans(z)

auc1 <- function(y, s) as.numeric(roc(y, s, quiet = TRUE, direction = "<")$auc)
A_score <- auc1(y, score)
ci <- as.numeric(ci.auc(roc(y, score, quiet = TRUE, direction = "<")))

res <- data.frame(item = c("n_PSC","n_Control","AUC_4gene_score","AUC_lo","AUC_hi"),
                  value = c(sum(y), sum(1-y), round(A_score,3), round(ci[1],3), round(ci[3],3)))
write.csv(res, file.path(RD, "U1_basic.csv"), row.names = FALSE)

## single-gene AUCs (direction-adjusted max)
sg <- data.frame(gene = G, AUC = sapply(G, function(g) max(auc1(y, rs[g,]), 1 - auc1(y, rs[g,]))))
write.csv(sg, file.path(RD, "U1_single_gene_auc.csv"), row.names = FALSE)

## ---------- logistic model + LOOCV ----------
df <- data.frame(y = y, t(z))
fit <- glm(y ~ ., data = df, family = binomial)
p_in <- fitted(fit)
loo <- numeric(length(y)); loo_p <- numeric(length(y))
for (i in seq_along(y)) {
  f <- glm(y ~ ., data = df[-i, ], family = binomial)
  loo_p[i] <- predict(f, newdata = df[i, , drop = FALSE], type = "response")
}
A_loo <- auc1(y, loo_p)
cat("AUC in-sample:", round(auc1(y, p_in), 3), " LOOCV:", round(A_loo, 3), "\n")

## calibration on LOO predictions
lp <- qlogis(pmin(pmax(loo_p, 1e-6), 1 - 1e-6))
cal <- glm(y ~ lp, family = binomial)
slope <- coef(cal)[2]; intercept <- coef(cal)[1]
brier <- mean((loo_p - y)^2)

## ---------- decision curve ----------
pt <- seq(0.05, 0.9, by = 0.01)
nb_model <- sapply(pt, function(p) {
  tp <- sum(loo_p >= p & y == 1); fp <- sum(loo_p >= p & y == 0); n <- length(y)
  tp/n - fp/n * p/(1-p)
})
nb_all <- sapply(pt, function(p) mean(y) - (1-mean(y)) * p/(1-p))

## ---------- stability selection (LASSO on 9 OPRDEGs) ----------
G9 <- c("COX5A","COX6B1","ATP5PD","TYMP","STXBP2","PSAP","THBS1","NPC2","COX8A")
G9 <- G9[G9 %in% rownames(rs)]
X9 <- t(scale(t(rs[G9, ])))
B <- 500; sel <- matrix(0, B, length(G9), dimnames = list(NULL, G9))
for (b in 1:B) {
  idx <- sample(seq_along(y), replace = TRUE)
  if (length(unique(y[idx])) < 2) next
  cvf <- try(cv.glmnet(t(X9[, idx]), y[idx], family = "binomial", alpha = 1, nfolds = 5), silent = TRUE)
  if (inherits(cvf, "try-error")) next
  cf <- as.matrix(coef(cvf, s = "lambda.min"))[-1, 1]
  sel[b, ] <- as.integer(cf != 0)
}
freq <- sort(colMeans(sel), decreasing = TRUE)

## ---------- permutation test of score AUC ----------
Bp <- 2000; null <- numeric(Bp)
for (b in 1:Bp) null[b] <- auc1(sample(y), score)
p_perm <- (sum(null >= A_score) + 1) / (Bp + 1)

## ---------- save ----------
write.csv(data.frame(
  metric = c("AUC_in_sample","AUC_LOOCV","calibration_slope","calibration_intercept","Brier_LOO","perm_p"),
  value  = round(c(auc1(y, p_in), A_loo, slope, intercept, brier, p_perm), 3)),
  file.path(RD, "U1_model.csv"), row.names = FALSE)
write.csv(data.frame(gene = names(freq), selection_freq = round(as.numeric(freq), 3)),
          file.path(RD, "U1_stability.csv"), row.names = FALSE)
write.csv(data.frame(threshold = pt, net_benefit_model = nb_model, net_benefit_all = nb_all),
          file.path(RD, "U1_dca.csv"), row.names = FALSE)

pdf(file.path(FD, "U1_calibration_DCA.pdf"), width = 7, height = 3.4)
par(mfrow = c(1,2), mar = c(4,4,2,1), las = 1)
plot(loo_p, y, xlim = c(0,1), ylim = c(-0.05,1.05), pch = 19, col = ifelse(y==1,"#C0392B","#2E86C1"),
     xlab = "Predicted probability (LOOCV)", ylab = "Observed", main = "Calibration")
lines(lowess(loo_p, y), col = "black", lwd = 2); abline(0,1,lty=2)
legend("bottomright", bty="n", cex=.8, legend = c(sprintf("slope = %.2f", slope), sprintf("Brier = %.3f", brier)))
plot(pt, nb_model, type = "l", lwd = 2, col = "#C0392B", ylim = c(-0.05, max(nb_model, nb_all, 0.1)),
     xlab = "Threshold probability", ylab = "Net benefit", main = "Decision curve")
lines(pt, nb_all, lty = 2, col = "grey40"); abline(h = 0, col = "grey80")
legend("topright", bty="n", cex=.8, legend = c("4-gene model","Treat all"), lty = c(1,2), col = c("#C0392B","grey40"))
dev.off()

cat("=== basic ===\n"); print(res)
cat("=== single gene ===\n"); print(sg)
cat("=== model ===\n"); print(read.csv(file.path(RD,"U1_model.csv")))
cat("=== stability ===\n"); print(read.csv(file.path(RD,"U1_stability.csv")))
