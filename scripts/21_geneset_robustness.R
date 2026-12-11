# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Robustness of the bulk result to the definition of the OXPHOS gene set
suppressPackageStartupMessages({library(pROC)})
E  <- RAW_INPUT
OP <- OPRG_FILE
T4 <- T4_FILE
GS <- GENESETS_DIR
RD <- RESULTS

read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  out <- lapply(lines, function(l) { p <- strsplit(l, "\t")[[1]]; p[-c(1,2)] })
  names(out) <- sapply(lines, function(l) strsplit(l, "\t")[[1]][1])
  out
}
kegg <- read_gmt(file.path(GS, "kegg.gmt"))
rea  <- read_gmt(file.path(GS, "reactome.gmt"))
sets <- list(
  OPRG_GeneCards = unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]])),
  KEGG_OXPHOS = kegg[["KEGG_OXIDATIVE_PHOSPHORYLATION"]],
  Reactome_RET = rea[["REACTOME_RESPIRATORY_ELECTRON_TRANSPORT"]],
  Reactome_TCA_RET = rea[["REACTOME_THE_CITRIC_ACID_TCA_CYCLE_AND_RESPIRATORY_ELECTRON_TRANSPORT"]])

## GSE159676
x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
ii <- which(m>100); m[ii] <- log2(m[ii]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])
t4 <- read.csv(T4, row.names=1); t4 <- t4[intersect(rownames(t4), colnames(rs)), ]

## GSE26566 / GSE32225
g <- read.csv(file.path(RD,"GSE26566_expr.csv"), check.names=FALSE, row.names=1)
m66 <- log2(pmax(as.matrix(g),1))
meta66 <- read.csv(file.path(RD,"GSE26566_meta.csv"), row.names=1)
grp66 <- setNames(as.character(meta66$group), rownames(meta66))[colnames(m66)]
sel66 <- grp66 %in% c("CCA","Surrounding"); m66 <- m66[,sel66]; grp66 <- grp66[sel66]
y66 <- as.integer(grp66=="CCA")

g2 <- read.csv(file.path(RD,"GSE32225_expr.csv"), check.names=FALSE, row.names=1)
m25 <- log2(pmax(as.matrix(g2),1))
meta25 <- read.csv(file.path(RD,"GSE32225_meta.csv"), row.names=1)
grp25 <- setNames(as.character(meta25$group), rownames(meta25))[colnames(m25)]
y25 <- as.integer(grp25=="ICC")

rows <- list()
for (nm in names(sets)) {
  gs <- intersect(sets[[nm]], rownames(rs))
  s <- colMeans(t(scale(t(rs[gs,]))), na.rm=TRUE)
  rho <- cor(s[rownames(t4)], t4$Hepatocyte, method="spearman")
  g66 <- intersect(sets[[nm]], rownames(m66)); s66 <- colMeans(t(scale(t(m66[g66,]))), na.rm=TRUE)
  a66 <- as.numeric(roc(y66, s66, quiet=TRUE, direction="<")$auc)
  g25 <- intersect(sets[[nm]], rownames(m25)); s25 <- colMeans(t(scale(t(m25[g25,]))), na.rm=TRUE)
  a25 <- as.numeric(roc(y25, s25, quiet=TRUE, direction="<")$auc)
  rows[[nm]] <- data.frame(set=nm, n_genes=length(sets[[nm]]), detected_159676=length(gs),
                           rho_hepatocyte=round(rho,3), AUC_GSE26566=round(a66,3),
                           AUC_GSE32225=round(a25,3))
}
tab <- do.call(rbind, rows)
print(tab, row.names=FALSE)
write.csv(tab, file.path(RD,"U8_geneset_robustness.csv"), row.names=FALSE)
