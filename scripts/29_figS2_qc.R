# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

source("00_palette.R")
# Fig S2: single-cell QC, clustering and per-sample cell numbers
suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(patchwork); library(dplyr)})
FD <- FIGS
RD <- RESULTS
obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds"))
th <- theme_classic(base_size=8) + theme(plot.title=element_text(size=8,face="bold"),
                                         axis.text=element_text(size=6.5))
meta <- data.frame(sample=obj$orig.ident, nFeature=obj$nFeature_RNA, nCount=obj$nCount_RNA,
                   mt=obj$percent.mt, cluster=obj$seurat_clusters)
meta$sample <- factor(meta$sample, labels=paste0("D",1:8))

pA <- ggplot(meta, aes(sample, nFeature, fill=sample)) + geom_violin(scale="width", linewidth=.2) +
  geom_boxplot(width=.12, outlier.size=.2, linewidth=.2) + scale_fill_viridis_d(option="D") +
  labs(title="Detected genes", x=NULL, y="Detected genes per cell") + th + theme(legend.position="none")
pB <- ggplot(meta, aes(sample, log10(nCount), fill=sample)) + geom_violin(scale="width", linewidth=.2) +
  geom_boxplot(width=.12, outlier.size=.2, linewidth=.2) + scale_fill_viridis_d(option="D") +
  labs(title="UMI counts", x=NULL, y="log10 UMI per cell") + th + theme(legend.position="none")
pC <- ggplot(meta, aes(sample, mt, fill=sample)) + geom_violin(scale="width", linewidth=.2) +
  geom_boxplot(width=.12, outlier.size=.2, linewidth=.2) + scale_fill_viridis_d(option="D") +
  labs(title="Mitochondrial reads", x=NULL, y="Mitochondrial read fraction (%)") + th + theme(legend.position="none")
um <- Embeddings(obj, "umap")
du <- data.frame(U1=um[,1], U2=um[,2], cluster=obj$seurat_clusters)
pD <- ggplot(du[sample(nrow(du), 25000),], aes(U1,U2,colour=cluster)) + geom_point(size=.2) +
  scale_colour_viridis_d(option="turbo") + theme_void(base_size=8) +
  theme(legend.position="none", plot.title=element_text(size=8,face="bold")) +
  labs(title=sprintf("%d clusters", length(unique(du$cluster))))
cnt <- meta %>% count(sample)
pE <- ggplot(cnt, aes(sample, n, fill=sample)) + geom_col(width=.7) + scale_fill_viridis_d(option="D") +
  labs(title="Cells per donor", x=NULL, y="Cells") + th + theme(legend.position="none")
fig <- (pA | pB | pC) / (pD | (pE | plot_spacer())) +
  plot_layout(heights=c(1,1.25)) + plot_annotation(tag_levels="A")
ggsave(file.path(FD,"FigS2_scrna_qc.pdf"), fig, width=7.4, height=5.6)
ggsave(file.path(FD,"FigS2_scrna_qc.png"), fig, width=7.4, height=5.6, dpi=300)
cat("saved\n")

## export individual panels
PD <- file.path(FD, "panels"); dir.create(PD, showWarnings = FALSE, recursive = TRUE)
save_panel(pA, "FigS2_A", 60, 55, "A", PD)
save_panel(pB, "FigS2_B", 60, 55, "B", PD)
save_panel(pC, "FigS2_C", 60, 55, "C", PD)
save_panel(pD, "FigS2_D", 90, 90, "D", PD)
save_panel(pE, "FigS2_E", 90, 60, "E", PD)

