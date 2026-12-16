# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Fig S6: re-derivation of the four-gene panel by RF / SVM-RFE / LASSO on GSE159676
suppressPackageStartupMessages({library(randomForest); library(e1071); library(glmnet)})
set.seed(20261210)
E  <- RAW_INPUT
RD <- RESULTS

x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
ii <- which(m>100); m[ii] <- log2(m[ii]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])
lines <- readLines(file.path(E,"GSE159676_series_matrix.txt"), warn=FALSE)
cond <- gsub('"','',strsplit(lines[startsWith(lines,"!Sample_characteristics_ch1")][1],"\t")[[1]][-1])
cond <- gsub("condition: ","",cond)
tab_i <- grep("^!series_matrix_table_begin", lines)[1]+1
gsm <- gsub('"','',strsplit(lines[tab_i],"\t")[[1]][-1]); grp <- setNames(cond, gsm)

G9 <- c("COX5A","COX6B1","ATP5PD","TYMP","STXBP2","PSAP","THBS1","NPC2","COX8A")
G9 <- G9[G9 %in% rownames(rs)]
psc <- colnames(rs)[14:25]; ctrl <- colnames(rs)[1:6]
sel <- c(psc, ctrl)
d <- data.frame(t(rs[G9, sel]))
y <- factor(c(rep("PSC", length(psc)), rep("Control", length(ctrl))), levels=c("PSC","Control"))
cat("samples:", nrow(d), " genes:", ncol(d), "\n")

## ---- random forest ----
rf <- randomForest(x=d, y=y, ntree=1000, importance=TRUE)
imp <- importance(rf, type=2)[, "MeanDecreaseGini"]
imp <- sort(imp, decreasing=TRUE)
print(round(imp,2))

## ---- SVM-RFE ----
svm_acc <- function(feats) {
  dd <- d[, feats, drop=FALSE]
  err <- 0
  for (i in seq_len(nrow(dd))) {
    fit <- svm(dd[-i,], y[-i], kernel="linear", cost=1, scale=TRUE)
    p <- predict(fit, dd[i,,drop=FALSE])
    err <- err + (p != y[i])
  }
 1 - err/nrow(dd)
}
feats <- colnames(d); acc <- c()
while (length(feats) > 1) {
  a <- svm_acc(feats); acc <- c(acc, a)
  fit <- svm(d[,feats,drop=FALSE], y, kernel="linear", cost=1, scale=TRUE)
  w <- t(fit$coefs) %*% fit$SV
  w <- abs(as.numeric(w)); names(w) <- feats
  feats <- names(sort(w, decreasing=TRUE))[-(length(feats))]
}
acc <- c(acc, svm_acc(feats))
svm_tab <- data.frame(n_features=length(acc):1, accuracy=round(acc,3))
print(svm_tab)

## ---- LASSO ----
X <- as.matrix(d)
cv <- cv.glmnet(X, y, family="binomial", alpha=1, nfolds=5)
cf <- as.matrix(coef(cv, s="lambda.min"))[-1,1]
lasso_genes <- names(cf)[cf != 0]
cat("LASSO genes at lambda.min:", paste(lasso_genes, collapse=", "), "\n")

out <- data.frame(gene=names(imp), rf_gini=round(as.numeric(imp),2),
                  rf_rank=seq_along(imp),
                  in_svm4=names(imp) %in% names(sort(imp, decreasing=TRUE))[1:4],
                  in_lasso=names(imp) %in% lasso_genes)
write.csv(out, file.path(RD,"FigS6_selection.csv"), row.names=FALSE)
write.csv(svm_tab, file.path(RD,"FigS6_svm_rfe.csv"), row.names=FALSE)

## ---------------- figure ----------------
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
FD <- FIGS
source("00_palette.R")
th <- theme_fig(8)
pA <- ggplot(data.frame(g=names(imp), v=as.numeric(imp)), aes(reorder(g,v), v)) +
  geom_col(aes(fill = g %in% c("COX5A","PSAP","THBS1","COX8A")), width=.65) +
  scale_fill_manual(values=c("TRUE"=PAL[["disease"]],"FALSE"="grey80")) +
  coord_flip() + labs(title="Random forest importance", x=NULL, y="Mean decrease in Gini") +
  th + theme(legend.position="none")
pB <- ggplot(svm_tab, aes(n_features, accuracy)) + geom_line(linewidth=.6, colour=PAL[["control"]]) +
  geom_point(size=1.5, colour=PAL[["control"]]) +
  geom_vline(xintercept=4, linetype=2, colour=PAL[["disease"]]) +
  scale_x_reverse(breaks=1:6) + ylim(.5, .9) +
  labs(title="SVM-RFE accuracy", x="Number of features", y="Leave-one-out accuracy") + th
cvd <- data.frame(lambda=cv$lambda, cvm=cv$cvm, lo=cv$cvlo, hi=cv$cvup)
pC <- ggplot(cvd, aes(log(lambda), cvm)) +
  geom_ribbon(aes(ymin=lo, ymax=hi), alpha=.2, fill=PAL[["neutral"]]) +
  geom_line(colour=PAL[["control"]], linewidth=.5) +
  geom_vline(xintercept=log(cv$lambda.min), linetype=2, colour=PAL[["disease"]]) +
  labs(title="LASSO cross-validation", x="log(lambda)", y="Binomial deviance") + th
fig <- (pA | pB | pC) + plot_annotation(tag_levels="A") &
  theme(plot.tag = element_text(size=9, face="bold"))
save_fig(fig, "FigS4_feature_selection", 180, 75, FD)
cat("figure saved\n")

## export individual panels
PD <- file.path(FD, "panels"); dir.create(PD, showWarnings = FALSE, recursive = TRUE)
save_panel(pA, "FigS4_A", 60, 80, "A", PD)
save_panel(pB, "FigS4_B", 60, 80, "B", PD)
save_panel(pC, "FigS4_C", 60, 80, "C", PD)

