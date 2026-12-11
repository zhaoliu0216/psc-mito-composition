# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Test whether a pathway-level OXPHOS score is more reproducible & discriminative than the 4-gene index
suppressPackageStartupMessages({library(pROC)})
E   <- RAW_INPUT
OP  <- OPRG_FILE
RD  <- RESULTS

o <- read.csv(OP, stringsAsFactors = FALSE)
cat("OPRG file cols:", paste(colnames(o), collapse=","), " n=", nrow(o), "\n")
opf <- colnames(o)[1]
oprg <- unique(trimws(o[[opf]])); oprg <- oprg[!is.na(oprg) & oprg != ""]
cat("OPRG n:", length(oprg), "\n")

## GSE159676
x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
idx <- which(m>100); m[idx] <- log2(m[idx]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])
psc <- colnames(rs)[14:25]
keep <- intersect(oprg, rownames(rs)); cat("OPRG found:", length(keep), "\n")
z <- t(scale(t(rs[keep, psc])))
s <- colMeans(z, na.rm=TRUE)
cat("pathway score a:", round(s[1:6],2), "\n b:", round(s[7:12],2), "\n")
cat("r(a,b) pathway:", round(cor(s[1:6], s[7:12]),3), " spearman:", round(cor(s[1:6],s[7:12],method="spearman"),3), "\n")

## 4-gene for comparison
G <- c("COX5A","PSAP","THBS1","COX8A")
z4 <- t(scale(t(rs[G, psc]))); s4 <- colMeans(z4)
cat("r(a,b) 4gene:", round(cor(s4[1:6], s4[7:12]),3), "\n")

## donor-level AUC (6 vs 6)
ctrl <- colnames(rs)[1:6]
dmat <- cbind(sapply(1:6, function(i) rowMeans(rs[, psc[c(i, i+6)], drop=FALSE])), rs[, ctrl])
colnames(dmat) <- c(paste0("D",1:6), paste0("C",1:6))
zd <- t(scale(t(dmat[keep,])))
sd_ <- colMeans(zd, na.rm=TRUE); y <- c(rep(1,6), rep(0,6))
r <- roc(y, sd_, quiet=TRUE, direction="<")
cat("pathway donor AUC:", round(as.numeric(r$auc),3), " wilcox p:", signif(wilcox.test(sd_[1:6], sd_[7:12])$p.value,3), "\n")

## external: GSE26566
ex <- read.csv(file.path(RD,"GSE26566_expr.csv"), check.names=FALSE, row.names=1)
mm <- log2(pmax(as.matrix(ex),1))
meta <- read.csv(file.path(RD,"GSE26566_meta.csv"), row.names=1)
grp <- setNames(as.character(meta$group), rownames(meta))[colnames(mm)]
sel <- grp %in% c("CCA","Surrounding"); mm <- mm[, sel]; grp <- grp[sel]
kk <- intersect(oprg, rownames(mm)); cat("GSE26566 OPRG found:", length(kk), "\n")
z2 <- t(scale(t(mm[kk,])))
s2 <- colMeans(z2, na.rm=TRUE); y2 <- as.integer(grp=="CCA")
r2 <- roc(y2, s2, quiet=TRUE, direction="<")
cat("GSE26566 pathway AUC:", round(as.numeric(r2$auc),3), " p:", signif(wilcox.test(s2[y2==1], s2[y2==0])$p.value,3), "\n")

## 4-gene external for comparison
z4b <- t(scale(t(mm[G,])))
s4b <- colMeans(z4b); r4 <- roc(y2, s4b, quiet=TRUE, direction="<")
cat("GSE26566 4gene AUC:", round(as.numeric(r4$auc),3), "\n")
