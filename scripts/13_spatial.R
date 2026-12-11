# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Spatial: 4 PSC + 4 healthy Visium sections — OXPHOS vs niche marker co-localisation
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(ggplot2); library(patchwork)})
set.seed(20261210)

V  <- VISIUM_DIR
OP <- OPRG_FILE
RD <- RESULTS
FD <- FIGS

meta <- data.frame(
  gsm = c("GSM7845914","GSM7845915","GSM7845916","GSM7845917",
          "GSM7697868","GSM7697869","GSM7697870","GSM7697871"),
  group = c(rep("PSC",4), rep("Healthy",4)),
  section = c("PSC011_A1","PSC011_B1","PSC011_C1","PSC011_D1",
              "C73_A1","C73_B1","C73_C1","C73_D1"), stringsAsFactors = FALSE)

oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
sets <- list(
  OXPHOS = oprg,
  HSC = c("COL1A1","COL1A2","COL3A1","ACTA2","PDGFRB","DCN","TAGLN","RGS5"),
  Cholangio = c("KRT7","KRT19","KRT8","EPCAM","SOX9","CFTR"),
  Macro = c("CD68","C1QA","C1QB","LYZ","CD163","AIF1"),
  Hepato = c("ALB","APOA1","APOB","TTR","SERPINA1","HP"))

all <- list()
for (i in seq_len(nrow(meta))) {
  g <- meta$gsm[i]; d <- file.path(V, g)
  x <- Read10X(d)
  o <- CreateSeuratObject(x, project = meta$section[i], min.cells = 3, min.features = 200)
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern = "^MT-")
  o <- subset(o, subset = nFeature_RNA > 200 & percent.mt < 30)
  o <- NormalizeData(o, verbose = FALSE)
  E <- GetAssayData(o, assay = "RNA", layer = "data")
  sc <- sapply(sets, function(gs) {
    gs <- intersect(gs, rownames(E)); if (!length(gs)) return(rep(NA, ncol(E)))
    Matrix::colMeans(E[gs, , drop = FALSE])
  })
  pos <- read.csv(file.path(d, "tissue_positions_list.csv.gz"), header = FALSE,
                  col.names = c("barcode","in_tissue","array_row","array_col","pxl_row","pxl_col"))
  rownames(pos) <- pos$barcode
  pos <- pos[colnames(o), ]
  df <- data.frame(spot = colnames(o), section = meta$section[i], group = meta$group[i],
                   x = pos$pxl_col, y = pos$pxl_row, in_tissue = pos$in_tissue,
                   sc, check.names = FALSE)
  all[[i]] <- df
  cat(meta$section[i], ncol(o), "spots\n")
}
sp <- do.call(rbind, all)
write.csv(sp, file.path(RD, "spatial_spots.csv"), row.names = FALSE)

## per-section correlations (in-tissue spots only)
sp2 <- sp[sp$in_tissue == 1, ]
cor_tab <- do.call(rbind, lapply(split(sp2, sp2$section), function(z) {
  data.frame(section = z$section[1], group = z$group[1], n = nrow(z),
             rho_HSC = cor(z$OXPHOS, z$HSC, method = "spearman"),
             rho_Cholangio = cor(z$OXPHOS, z$Cholangio, method = "spearman"),
             rho_Macro = cor(z$OXPHOS, z$Macro, method = "spearman"),
             rho_Hepato = cor(z$OXPHOS, z$Hepato, method = "spearman"),
             mean_OXPHOS = mean(z$OXPHOS), mean_HSC = mean(z$HSC))
}))
write.csv(cor_tab, file.path(RD, "spatial_section_correlations.csv"), row.names = FALSE)
print(cor_tab, digits = 3)

## figures
sec_order <- c("PSC011_A1","PSC011_B1","PSC011_C1","PSC011_D1",
               "C73_A1","C73_B1","C73_C1","C73_D1")
mk <- function(s) {
  z <- sp2[sp2$section == s, ]
  ggplot(z, aes(x, -y, colour = OXPHOS)) + geom_point(size = .5) +
    scale_colour_gradient2(low = "#2E86C1", mid = "grey92", high = "#C0392B",
                           midpoint = mean(sp2$OXPHOS)) +
    coord_fixed() + theme_void() +
    labs(title = ifelse(grepl("^PSC", s), "PSC", "Healthy")) +
    theme(plot.title = element_text(size = 7, face = "bold"), legend.position = "none")
}
grid <- wrap_elements(wrap_plots(lapply(sec_order, mk), ncol = 4))

pB <- ggplot(sp2, aes(HSC, OXPHOS, colour = group)) + geom_point(size = .3, alpha = .35) +
  geom_smooth(method = "lm", se = FALSE, linewidth = .7) +
  scale_colour_manual(values = c(PSC = "#C0392B", Healthy = "#2E86C1")) +
  labs(title = "OXPHOS vs HSC score (all in-tissue spots)",
       x = "HSC marker score", y = "OXPHOS score") +
  theme_classic(base_size = 8) +
  theme(legend.position = c(.98, .02), legend.justification = c(1, 0),
        legend.title = element_blank(), legend.key.size = unit(.28, "cm"),
        legend.text = element_text(size = 6), plot.title = element_text(size = 8, face = "bold"))

pC <- ggplot(cor_tab, aes(reorder(section, rho_HSC), rho_HSC, fill = group)) +
  geom_col(width = .65) + geom_hline(yintercept = 0) +
  scale_fill_manual(values = c(PSC = "#C0392B", Healthy = "#2E86C1")) +
  labs(title = "OXPHOS-HSC correlation per section", x = NULL, y = "Spearman rho") +
  theme_classic(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
                                       legend.position = "none",
                                       plot.title = element_text(size = 8, face = "bold"))

library(reshape2)
cm <- melt(cor_tab[, c("section","group","rho_HSC","rho_Cholangio","rho_Macro","rho_Hepato")],
           id.vars = c("section","group"))
cm$variable <- factor(cm$variable, levels = c("rho_HSC","rho_Cholangio","rho_Macro","rho_Hepato"),
                      labels = c("HSC","Cholangiocyte","Macrophage","Hepatocyte"))
cm$section <- factor(cm$section, levels = sec_order)
pD <- ggplot(cm, aes(section, variable, fill = value)) + geom_tile(colour = "white", linewidth = .6) +
  geom_text(aes(label = sprintf("%.2f", value)), size = 2.1) +
  scale_fill_gradient2(low = "#2E86C1", mid = "white", high = "#C0392B", midpoint = 0,
                       limits = c(-.6, .6), name = "rho") +
  labs(title = "Spatial co-localisation by marker and section", x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        panel.grid = element_blank(), plot.title = element_text(size = 8, face = "bold"),
        legend.key.width = unit(.3, "cm"), legend.title = element_text(size = 6),
        legend.text = element_text(size = 6))

fig <- grid / (pB | pC) / pD + plot_layout(heights = c(1.15, 1, .9)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FD, "Fig4_spatial.pdf"), fig, width = 7.4, height = 8.4)
ggsave(file.path(FD, "Fig4_spatial.png"), fig, width = 7.4, height = 8.4, dpi = 300)
cat("DONE\n")
