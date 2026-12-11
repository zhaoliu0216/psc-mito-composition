# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Fix: join layers (Seurat v5 split layers) and recompute annotation + OXPHOS score
suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(patchwork)})
RD <- RESULTS
FD <- FIGS
OP <- OPRG_FILE

obj <- readRDS(file.path(RD, "psc_scrna_atlas.rds"))
obj <- JoinLayers(obj)
cat("cells:", ncol(obj), " layers:", Layers(obj[["RNA"]]), "\n")

markers <- list(
  Cholangiocyte = c("KRT7","KRT19","SOX9","EPCAM","KRT8"),
  Hepatocyte    = c("ALB","TTR","HAMP","APOA1","CYP2E1","APOB","SERPINA1"),
  HSC           = c("COL1A1","COL1A2","ACTA2","PDGFRB","RGS5","DCN"),
  Macrophage    = c("CD68","LYZ","C1QA","C1QB","CD163","FCGR3A","AIF1"),
  T_cell        = c("CD3D","CD3E","TRAC","CD2","IL7R"),
  B_cell        = c("CD79A","MS4A1","CD19","BANK1"),
  Plasma_cell   = c("MZB1","JCHAIN","XBP1","SDC1"),
  NK_cell       = c("NKG7","GNLY","KLRD1","NCAM1","KLRF1"),
  Endothelial   = c("PECAM1","VWF","CLDN5","CDH5","ENG"))
E <- GetAssayData(obj, assay = "RNA", layer = "data")
sc <- sapply(markers, function(g) {
  g <- intersect(g, rownames(E))
  Matrix::colMeans(E[g, , drop = FALSE])
})
ct <- colnames(sc)[max.col(sc, ties.method = "first")]
ct[apply(sc, 1, max) < 0.3] <- "Other"
obj$celltype <- ct
print(table(obj$celltype))

oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
oprg <- intersect(oprg, rownames(E)); cat("OPRG:", length(oprg), "\n")
sub <- as.matrix(E[oprg, ])
zs <- t(scale(t(sub)))              # z per gene across cells
score <- colMeans(zs, na.rm = TRUE)
obj$OXPHOSz <- score

meta <- data.frame(cell = colnames(obj), sample = obj$orig.ident, cluster = obj$seurat_clusters,
                   celltype = obj$celltype, OXPHOS = score, stringsAsFactors = FALSE)
write.csv(meta, file.path(RD, "scrna_cellmeta.csv"), row.names = FALSE)

agg <- aggregate(OXPHOS ~ celltype, meta, function(x) c(length(x), mean(x), median(x)))
agg2 <- data.frame(celltype = agg$celltype, n = agg$OXPHOS[,1],
                   mean = round(agg$OXPHOS[,2],3), median = round(agg$OXPHOS[,3],3))
agg2 <- agg2[order(-agg2$mean), ]; write.csv(agg2, file.path(RD,"scrna_oxphos_by_celltype.csv"), row.names=FALSE)
print(agg2)

p1 <- DimPlot(obj, group.by="celltype", label=TRUE, repel=TRUE) + NoLegend() + ggtitle("Lineages")
p2 <- FeaturePlot(obj, features="OXPHOSz") + ggtitle("OXPHOS (z)")
p3 <- VlnPlot(obj, features="OXPHOSz", group.by="celltype", pt.size=0) + NoLegend()
pdf(file.path(FD,"scrna_atlas_oxphos.pdf"), width=13, height=4)
print(p1 | p2 | p3)
dev.off()
saveRDS(obj, file.path(RD,"psc_scrna_atlas_fixed.rds"))
cat("DONE\n")
