# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Fig 2: single-cell OXPHOS landscape (lineage-resolved, donor-level statistics)
suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(patchwork); library(dplyr)})
set.seed(20261210)
RD <- RESULTS
FD <- FIGS

obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds"))
um <- Embeddings(obj, "umap")
meta <- read.csv(file.path(RD, "scrna_cellmeta_qc2.csv"), stringsAsFactors = FALSE)
meta <- meta[match(rownames(um), meta$cell), ]
stopifnot(all(meta$cell == rownames(um)))
df <- data.frame(UMAP1 = um[,1], UMAP2 = um[,2], celltype = meta$celltype,
                 OXPHOS = meta$OXPHOS, sample = meta$sample)

ord <- df %>% group_by(celltype) %>% summarise(m = median(OXPHOS), n = n()) %>%
  filter(celltype != "Other") %>% arrange(m)
lv <- ord$celltype
source("00_palette.R")
th <- theme_fig(8)
## lineage colours follow the shared semantic palette where the lineage is named there
pal <- c(Cholangiocyte = PAL[["cholangio"]], HSC = PAL[["hsc"]], Endothelial = "#009E73",
         Macrophage = PAL[["immune"]], Hepatocyte = PAL[["hepatocyte"]], NK_cell = "#7F8C8D",
         T_cell = "#B2BABB", B_cell = "#34495E", Plasma_cell = "#D35400")
df$celltype <- factor(df$celltype, levels = c(lv, "Other"))

pA <- ggplot(df[sample(nrow(df), 25000), ], aes(UMAP1, UMAP2, colour = celltype)) +
  geom_point(size = .25, alpha = .6) +
  scale_colour_manual(values = pal) +
  guides(colour = guide_legend(override.aes = list(size = 2), ncol = 1)) +
  labs(title = "Lineages") + theme_void(base_size = 8) +
  theme(legend.position = "right", legend.key.size = unit(.28, "cm"),
        legend.text = element_text(size = 6), legend.title = element_blank(),
        plot.title = element_text(size = 8, face = "bold"))

pB <- ggplot(df[sample(nrow(df), 25000), ], aes(UMAP1, UMAP2, colour = OXPHOS)) +
  geom_point(size = .25, alpha = .7) +
  scale_colour_gradient2(low = PAL[["control"]], mid = "grey92", high = PAL[["disease"]], midpoint = 0) +
  labs(title = "OXPHOS score") + theme_void(base_size = 8) +
  theme(plot.title = element_text(size = 8, face = "bold"),
        legend.key.width = unit(.3, "cm"), legend.text = element_text(size = 6))

dC <- df[df$celltype != "Other", ]
dC$celltype <- factor(dC$celltype, levels = names(sort(tapply(dC$OXPHOS, dC$celltype, median), decreasing = TRUE)))
pC <- ggplot(dC, aes(celltype, OXPHOS, fill = celltype)) +
  geom_violin(scale = "width", linewidth = .2) + geom_boxplot(width = .12, outlier.size = .2, linewidth = .2) +
  scale_fill_manual(values = pal) +
  labs(title = "OXPHOS by lineage", x = NULL, y = "OXPHOS score (z)") +
  theme_classic(base_size = 8) + theme(legend.position = "none",
                                       axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
                                       plot.title = element_text(size = 8, face = "bold"))

## donor-level paired values
dm <- df %>% filter(celltype %in% c("HSC","Macrophage","T_cell","Hepatocyte")) %>%
  group_by(sample, celltype) %>% summarise(m = mean(OXPHOS), n = n(), .groups = "drop") %>%
  filter(n >= 30)
pD <- ggplot(dm, aes(celltype, m, group = sample)) +
  geom_line(colour = "grey70", linewidth = .3) +
  geom_point(aes(colour = celltype), size = 1.6) +
  scale_colour_manual(values = pal) +
  labs(title = "Per-donor OXPHOS", x = NULL, y = "Mean OXPHOS score") +
  theme_classic(base_size = 8) + theme(legend.position = "none",
                                       axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
                                       plot.title = element_text(size = 8, face = "bold"))

## composition per donor
comp <- as.data.frame(prop.table(table(df$sample, df$celltype), 1))
names(comp) <- c("sample", "celltype", "frac")
comp <- comp[comp$celltype != "Other", ]
comp$celltype <- factor(comp$celltype, levels = c(lv, "Other"))
comp$sample <- factor(comp$sample, labels = paste0("D", 1:8))
pE <- ggplot(comp, aes(sample, frac, fill = celltype)) +
  geom_col(width = .78, colour = NA) +
  scale_fill_manual(values = pal) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(title = "Cell composition per donor", x = NULL, y = "Fraction of cells") +
  theme_classic(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        legend.position = "right", legend.key.size = unit(.25, "cm"),
        legend.text = element_text(size = 5.5), legend.title = element_blank(),
        plot.title = element_text(size = 8, face = "bold"))

fig <- ((pA | pB) / (pC | pD) / pE) +
  plot_layout(heights = c(1.05, 1, .75)) + plot_annotation(tag_levels = "A")
save_fig(fig, "Fig2_scrna_v3", 180, 200, FD)


## donor-level stats table
w <- reshape(as.data.frame(dm[, c("sample","celltype","m")]), idvar = "sample",
             timevar = "celltype", direction = "wide")
names(w) <- sub("m\\.", "", names(w))
write.csv(w, file.path(RD, "Fig2_donor_means.csv"), row.names = FALSE)
print(w, digits = 3)
for (p in list(c("HSC","Macrophage"), c("HSC","T_cell"), c("Macrophage","T_cell"))) {
  ok <- complete.cases(w[, p])
  cat(p[1], "vs", p[2], "n=", sum(ok), "median diff=",
      round(median(w[ok,p[1]] - w[ok,p[2]]),3),
      "P=", signif(wilcox.test(w[ok,p[1]], w[ok,p[2]], paired = TRUE)$p.value, 3), "\n")
}
cat("Fig2 saved\n")

## export individual panels
PD <- file.path(FD, "panels"); dir.create(PD, showWarnings = FALSE, recursive = TRUE)
save_panel(pA, "Fig2_A", 90, 75, "A", PD)
save_panel(pB, "Fig2_B", 90, 75, "B", PD)
save_panel(pC, "Fig2_C", 90, 70, "C", PD)
save_panel(pD, "Fig2_D", 90, 70, "D", PD)
save_panel(pE, "Fig2_E", 180, 65, "E", PD)

