# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Re-run atlas with relaxed QC (hepatocytes are lost by nCount<10k / nFeature<5k)
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(ggplot2); library(patchwork)})
set.seed(20261210)
options(future.globals.maxSize = 6 * 1024^3)

RAW <- SCRNA_RAW
OP  <- OPRG_FILE
RD  <- RESULTS
FD  <- FIGS

samples <- list.dirs(RAW, recursive = FALSE, full.names = FALSE)
objs <- list()
for (s in samples) {
  d <- Read10X(file.path(RAW, s))
  o <- CreateSeuratObject(d, project = s, min.cells = 3, min.features = 200)
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern = "^MT-")
  n0 <- ncol(o)
  o <- subset(o, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 &
                    nCount_RNA > 500 & nCount_RNA < 30000 & percent.mt < 25)
  if (ncol(o) > 8000) o <- subset(o, cells = sample(colnames(o), 8000))
  cat(s, n0, "->", ncol(o), "\n", sep = " ")
  objs[[s]] <- o
}
obj <- merge(objs[[1]], y = objs[-1], add.cell.ids = samples)
obj <- JoinLayers(obj)
cat("merged:", ncol(obj), "\n")

obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.6, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)
cat("clusters:", length(levels(obj$seurat_clusters)), "\n")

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
sc <- sapply(markers, function(g) { g <- intersect(g, rownames(E)); Matrix::colMeans(E[g, , drop = FALSE]) })
ct <- colnames(sc)[max.col(sc, ties.method = "first")]
ct[apply(sc, 1, max) < 0.3] <- "Other"
obj$celltype <- ct
print(table(obj$celltype))

oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
oprg <- intersect(oprg, rownames(E))
zs <- t(scale(t(as.matrix(E[oprg, ]))))
obj$OXPHOSz <- colMeans(zs, na.rm = TRUE)

meta <- data.frame(cell = colnames(obj), sample = obj$orig.ident, cluster = obj$seurat_clusters,
                   celltype = obj$celltype, OXPHOS = obj$OXPHOSz,
                   nCount = obj$nCount_RNA, nFeature = obj$nFeature_RNA, stringsAsFactors = FALSE)
write.csv(meta, file.path(RD, "scrna_cellmeta_qc2.csv"), row.names = FALSE)

agg <- aggregate(OXPHOS ~ celltype, meta, function(x) c(length(x), mean(x), median(x)))
agg2 <- data.frame(celltype = agg$celltype, n = agg$OXPHOS[,1],
                   mean = round(agg$OXPHOS[,2],3), median = round(agg$OXPHOS[,3],3))
agg2 <- agg2[order(-agg2$mean), ]
write.csv(agg2, file.path(RD, "scrna_oxphos_by_celltype_qc2.csv"), row.names = FALSE)
print(agg2)
cat("hepatocyte fraction:", round(mean(meta$celltype=="Hepatocyte"),3), "\n")

p1 <- DimPlot(obj, group.by="celltype", label=TRUE, repel=TRUE) + NoLegend() + ggtitle("Lineages (relaxed QC)")
p2 <- FeaturePlot(obj, features="OXPHOSz") + ggtitle("OXPHOS (z)")
p3 <- VlnPlot(obj, features="OXPHOSz", group.by="celltype", pt.size=0) + NoLegend()
pdf(file.path(FD,"scrna_atlas_oxphos_qc2.pdf"), width=13, height=4)
print(p1 | p2 | p3); dev.off()
saveRDS(obj, file.path(RD,"psc_scrna_atlas_qc2.rds"))
cat("DONE\n")
