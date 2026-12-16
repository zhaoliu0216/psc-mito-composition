# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Donor-level (n=8) comparison of OXPHOS by lineage: cells are not independent replicates
m <- read.csv("D:/DSH-home/B-我的资料/PSC手稿/26.12重建/02_结果/scrna_cellmeta_qc2.csv", stringsAsFactors = FALSE)
m <- m[m$celltype != "Other", ]
tab <- aggregate(OXPHOS ~ sample + celltype, m, mean)
cnt <- aggregate(OXPHOS ~ sample + celltype, m, length)
tab$n <- cnt$OXPHOS
# keep cell types present in >=4 donors
keep <- names(which(table(tab$celltype) >= 4))
tab <- tab[tab$celltype %in% keep, ]
w <- reshape(tab[, c("sample","celltype","OXPHOS")], idvar="sample", timevar="celltype", direction="wide")
names(w) <- sub("OXPHOS\\.", "", names(w))
print(w, digits = 3)

cat("\n--- paired tests across donors (Wilcoxon signed-rank) ---\n")
pairs <- list(c("HSC","Macrophage"), c("HSC","T_cell"), c("HSC","Hepatocyte"),
              c("Macrophage","T_cell"), c("Cholangiocyte","HSC"))
for (p in pairs) {
  if (all(p %in% names(w))) {
    ok <- complete.cases(w[, p])
    if (sum(ok) >= 5) {
      tt <- wilcox.test(w[ok, p[1]], w[ok, p[2]], paired = TRUE)
      cat(sprintf("%-14s vs %-12s n=%d  median diff=%+.3f  P=%.4f\n",
                  p[1], p[2], sum(ok), median(w[ok,p[1]] - w[ok,p[2]]), tt$p.value))
    }
  }
}
cat("\n--- per-donor ranking ---\n")
for (i in 1:nrow(w)) {
  v <- unlist(w[i, -1]); v <- v[!is.na(v)]
  cat(w$sample[i], ":", paste(names(sort(v, decreasing=TRUE))[1:3], collapse=" > "), "\n")
}
