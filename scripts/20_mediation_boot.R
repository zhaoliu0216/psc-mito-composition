# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Bootstrap CI for mediation (donor-level: 6 PSC donors x 2 biopsies averaged, 6 controls)
suppressPackageStartupMessages({library(pROC)})
set.seed(20261210)
E  <- RAW_INPUT
OP <- OPRG_FILE
T4 <- T4_FILE
RD <- RESULTS

x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
ii <- which(m>100); m[ii] <- log2(m[ii]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])
lines <- readLines(file.path(E,"GSE159676_series_matrix.txt"), warn=FALSE)
cond <- gsub('"','',strsplit(lines[startsWith(lines,"!Sample_characteristics_ch1")][1],"\t")[[1]][-1])
cond <- gsub("condition: ","",cond)
tab_i <- grep("^!series_matrix_table_begin", lines)[1]+1
gsm <- gsub('"','',strsplit(lines[tab_i],"\t")[[1]][-1])
grp <- setNames(cond, gsm)
oprg <- unique(trimws(read.csv(OP, stringsAsFactors=FALSE)[[1]])); oprg <- oprg[oprg %in% rownames(rs)]
sp <- colMeans(t(scale(t(rs[oprg,]))), na.rm=TRUE)
t4 <- read.csv(T4, row.names=1)

psc <- colnames(rs)[14:25]                 # 12 PSC arrays, 6 donors x 2 biopsies
donor <- rep(1:6, 2)
sP_d <- sapply(1:6, function(i) mean(sp[psc[donor==i]]))
hep_d <- sapply(1:6, function(i) mean(t4[psc[donor==i], "Hepatocyte"]))
ctrl <- colnames(rs)[1:6]
sP_c <- sp[ctrl]; hep_c <- t4[ctrl, "Hepatocyte"]

d <- data.frame(y = as.numeric(scale(c(sP_d, sP_c))),
                x = c(rep(1,6), rep(0,6)),
                M = as.numeric(scale(c(hep_d, hep_c))))
cat("n =", nrow(d), " PSC =", sum(d$x), "\n")

med <- function(dd) {
  ct <- unname(coef(lm(y ~ x, dd))[2])
  ad <- unname(coef(lm(M ~ x, dd))[2])
  bd <- unname(coef(lm(y ~ x + M, dd))[3])
  cd <- unname(coef(lm(y ~ x + M, dd))[2])
  c(total=ct, direct=cd, prop=(ct-cd)/ct, a=ad, b=bd)
}
est <- med(d); print(round(est,3))

B <- 5000; set.seed(7)
boot <- matrix(NA, B, 5, dimnames=list(NULL, names(est)))
for (b in 1:B) {
  i1 <- sample(which(d$x==1), 6, replace=TRUE); i0 <- sample(which(d$x==0), 6, replace=TRUE)
  boot[b,] <- tryCatch(med(d[c(i1,i0),]), error=function(e) rep(NA,5))
}
ok <- complete.cases(boot)
ci <- apply(boot[ok,], 2, quantile, c(.025,.5,.975), na.rm=TRUE)
print(round(ci,3))
cat("successful:", sum(ok), " P(prop>0):", round(mean(boot[ok,"prop"]>0),3), "\n")

out <- data.frame(term=names(est), est=round(est,3),
                  lo=round(ci[1,],3), median=round(ci[2,],3), hi=round(ci[3,],3))
write.csv(out, file.path(RD,"U7_mediation_bootstrap.csv"), row.names=FALSE)
print(out)

write.csv(data.frame(prop = boot[ok, "prop"]), file.path(RD, "U7_boot_draws.csv"), row.names = FALSE)
cat("saved U7_boot_draws.csv with", sum(ok), "draws\n")
