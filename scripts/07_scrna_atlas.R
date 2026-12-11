# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# scRNA: rebuild PSC atlas from 8 raw 10x samples, annotate lineages, score OXPHOS
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(ggplot2); library(patchwork)
})
set.seed(20261210)
options(future.globals.maxSize = 4 * 1024^3)

RAW <- SCRNA_RAW
OP  <- OPRG_FILE
RD  <- RESULTS
FD  <- FIGS

samples <- list.dirs(RAW, recursive = FALSE, full.names = FALSE)
cat("samples:", paste(samples, collapse=","), "\n")
objs <- list()
for (s in samples) {
  d <- Read10X(file.path(RAW, s))
  o <- CreateSeuratObject(d, project = s, min.cells = 3, min.features = 200)
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern = "^MT-")
  o <- subset(o, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 &
                    nCount_RNA > 500 & nCount_RNA < 10000 & percent.mt < 20)
  if (ncol(o) > 6000) o <- subset(o, cells = sample(colnames(o), 6000))
  cat(s, "->", ncol(o), "cells\n", flush.time <- TRUE)
  objs[[s]] <- o
}
obj <- merge(objs[[1]], y = objs[-1], add.cell.ids = samples)
cat("merged:", ncol(obj), "cells\n")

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
  Hepatocyte    = c("ALB","TTR","HAMP","APOA1","CYP2E1"),
  HSC           = c("COL1A1","COL1A2","ACTA2","PDGFRB","RGS5"),
  Macrophage    = c("CD68","LYZ","C1QA","C1QB","CD163","FCGR3A"),
  T_cell        = c("CD3D","CD3E","TRAC","CD2"),
  B_cell        = c("CD79A","MS4A1","CD19","BANK1"),
  Plasma_cell   = c("MZB1","JCHAIN","XBP1","SDC1"),
  NK_cell       = c("NKG7","GNLY","KLRD1","NCAM1"),
  Endothelial   = c("PECAM1","VWF","CLDN5","CDH5"))
sc <- sapply(markers, function(g) {
  g <- intersect(g, rownames(obj)); if (!length(g)) return(rep(NA, ncol(obj)))
  colMeans(obj[["RNA"]]$data[g, , drop = FALSE])
})
ct <- colnames(sc)[apply(sc, 1, function(z) if (all(is.na(z))) NA else which.max(z))]
ct[apply(sc, 1, function(z) max(z, na.rm = TRUE)) < 0.3] <- "Other"
obj$celltype <- ct
print(table(obj$celltype))

oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
oprg <- intersect(oprg, rownames(obj)); cat("OPRGs found:", length(oprg), "\n")
obj <- AddModuleScore(obj, features = list(oprg), name = "OXPHOS", seed = 1)

meta <- data.frame(cell = colnames(obj), sample = obj$orig.ident,
                   cluster = obj$seurat_clusters, celltype = obj$celltype,
                   OXPHOS = obj$OXPHOS1, stringsAsFactors = FALSE)
write.csv(meta, file.path(RD, "scrna_cellmeta.csv"), row.names = FALSE)

agg <- aggregate(OXPHOS ~ celltype, meta, function(x) c(n=length(x), mean=mean(x), median=median(x)))
agg2 <- data.frame(celltype = agg$celltype, n = agg$OXPHOS[,1],
                   mean = round(agg$OXPHOS[,2],3), median = round(agg$OXPHOS[,3],3))
agg2 <- agg2[order(-agg2$mean), ]
write.csv(agg2, file.path(RD, "scrna_oxphos_by_celltype.csv"), row.names = FALSE)
print(agg2)

p1 <- DimPlot(obj, group.by = "celltype", label = TRUE, repel = TRUE) + NoLegend() + ggtitle("Lineages")
p2 <- FeaturePlot(obj, features = "OXPHOS1") + ggtitle("OXPHOS score")
p3 <- VlnPlot(obj, features = "OXPHOS1", group.by = "celltype", pt.size = 0) + NoLegend()
pdf(file.path(FD, "scrna_atlas_oxphos.pdf"), width = 12, height = 4.2)
print((p1 | p2 | p3))
dev.off()
saveRDS(obj, file.path(RD, "psc_scrna_atlas.rds"))
cat("DONE\n")
