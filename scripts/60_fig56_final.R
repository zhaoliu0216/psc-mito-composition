# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Final Fig 5 (6 panels) and Fig 6 (6 panels) with the shared palette and JTM dimensions
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr)})
source("00_palette.R")
RD <- RESULTS
FD <- FIGS
th <- theme_fig(8)

## ---------------- Fig 5 ----------------
tot <- read.csv(file.path(RD, "U13_lr_totals.csv"))
tot$cell_type <- factor(tot$cell_type, levels = tot$cell_type[order(tot$outgoing)])
tl <- tot %>% select(cell_type, outgoing, incoming) %>% pivot_longer(-cell_type)
tl$hi <- tl$cell_type %in% c("HSC", "Cholangiocyte")
pA <- ggplot(tl, aes(value, cell_type, fill = name, alpha = hi)) +
  geom_col(position = position_dodge(width = .7), width = .62, colour = NA) +
  scale_fill_manual(values = c(outgoing = PAL[["hsc"]], incoming = PAL[["light"]]), name = NULL) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = .55), guide = "none") +
  labs(title = "Signalling strength", x = "Total interaction score", y = NULL) + th

lr <- read.csv(file.path(RD, "U13_lr_interactions_999.csv"))
top <- lr %>% filter(padj < 0.05, sender %in% c("HSC", "Cholangiocyte")) %>% arrange(desc(score)) %>%
  head(16) %>% mutate(receiver = factor(receiver, levels = rev(unique(receiver[order(score)]))))
pB <- ggplot(top, aes(pair, receiver, size = score, colour = sender)) + geom_point() +
  scale_colour_manual(values = c(HSC = PAL[["hsc"]], Cholangiocyte = PAL[["cholangio"]]), name = "sender") +
  scale_size_continuous(range = c(.5, 3.6), name = "score") +
  labs(title = "Niche ligand-receptor pairs", x = NULL, y = NULL) + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

mat <- read.csv(file.path(RD, "U19_lr_matrix.csv"), row.names = 1)
mat <- mat[rownames(mat) != "Other", , drop = FALSE]
mat <- mat[, colnames(mat) != "Other", drop = FALSE]
ml <- mat %>% tibble::rownames_to_column("sender") %>%
  pivot_longer(-sender, names_to = "receiver", values_to = "score")
mat <- mat[rownames(mat) != "Other", , drop = FALSE]
mat <- mat[, colnames(mat) != "Other", drop = FALSE]
ord <- rownames(mat)[order(rowSums(mat))]
ml$sender <- factor(ml$sender, levels = ord); ml$receiver <- factor(ml$receiver, levels = ord)
pC <- ggplot(ml, aes(sender, receiver, fill = score)) + geom_tile(colour = "white", linewidth = .35) +
  scale_fill_viridis_c(option = "magma", name = "score") +
  labs(title = "Sender-receiver matrix", x = NULL, y = NULL) + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

pd <- read.csv(file.path(RD, "U19_lr_per_donor.csv"))
dl <- sort(unique(pd$donor)); pd$donor_lab <- factor(unname(setNames(paste0("D", seq_along(dl)), dl)[pd$donor]),
                                                    levels = paste0("D", seq_along(dl)))
pd$donor <- pd$donor_lab
pD <- ggplot(pd, aes(donor, pair, fill = score)) + geom_tile(colour = "white", linewidth = .35) +
  scale_fill_viridis_c(option = "viridis", na.value = "grey90", name = "score") +
  labs(title = "Per-donor consistency", x = NULL, y = NULL) + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5.4),
        axis.text.y = element_text(size = 5.8))

sp <- read.csv(file.path(RD, "U19_lr_spatial.csv"))
mk <- function(v, ttl) ggplot(sp, aes(col, -row, colour = .data[[v]])) + geom_point(size = .40) +
  scale_colour_gradient(low = "grey88", high = "#7B241C", name = "log2 CPM",
                        limits = c(0, max(sp$SPP1, sp$CD44))) +
  coord_fixed() + theme_void(base_size = 8) +
  theme(legend.position = "right", legend.key.height = unit(.35, "cm"),
        legend.key.width = unit(.18, "cm"), legend.text = element_text(size = 5.5),
        legend.title = element_text(size = 5.8),
        plot.title = element_text(size = 6.8, face = "bold")) + labs(title = ttl)
pE <- mk("SPP1", "SPP1"); pF <- mk("CD44", "CD44")

fig5 <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_layout(heights = c(1, 1.05, .95)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 9, face = "bold"))
save_fig(fig5, "Fig5_communication_v4", 180, 200, FD)

## ---------------- Fig 6 ----------------
au <- read.csv(file.path(RD, "U14_cross_cohort_audit.csv"))
ORD <- c("GSE159676", "GSE26566", "GSE32225", "GSE303271")
au <- au[match(ORD, au$cohort), ]
au$label <- paste0(au$cohort, " (", au$n, ")")
au$label <- factor(au$label, levels = rev(au$label))          # first cohort at the top

dl <- au %>% select(cohort, label, rho_hep, rho_imm) %>% pivot_longer(c(rho_hep, rho_imm)) %>%
  mutate(compartment = ifelse(name == "rho_hep", "Hepatocyte", "Immune"))
pA6 <- ggplot(dl, aes(value, label)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .3, linetype = 2) +
  geom_line(aes(group = label), colour = "grey80", linewidth = .45) +
  geom_point(aes(colour = compartment), size = 1.9) +
  scale_colour_manual(values = c(Hepatocyte = PAL[["hepatocyte"]], Immune = PAL[["immune"]]), name = NULL) +
  coord_cartesian(xlim = c(-0.62, 0.52)) +
  labs(title = "Score versus composition",
       x = "Spearman rho", y = NULL) + th +
  theme(axis.text.y = element_text(size = 6.2), plot.subtitle = element_text(size = 6, colour = "grey35"))

sc1 <- read.csv(file.path(RD, "U20_scatter_GSE159676.csv"))
sc2 <- read.csv(file.path(RD, "U20_scatter_GSE32225.csv"))
g66 <- read.csv(file.path(RD, "U9_GSE26566_fractions.csv"))
m66 <- read.csv(file.path(RD, "GSE26566_meta.csv"), row.names = 1)
g66$group <- as.character(m66$group)[match(g66$sample, rownames(m66))]
sc3 <- data.frame(cohort = "GSE26566", sample = g66$sample,
                  group = ifelse(g66$group == "CCA", "CCA", "Surrounding"),
                  hep = g66$hep_frac, score = g66$pathway)
sc4 <- read.csv(file.path(RD, "U10_GSE303271_full.csv"))
sc4 <- data.frame(cohort = "GSE303271", sample = sc4$sample, group = sc4$group,
                  hep = sc4$hep, score = sc4$oxphos)
S <- rbind(sc1[, c("cohort","sample","group","hep","score")], sc3, sc2, sc4)
S$cohort <- factor(S$cohort, levels = ORD)

pB6 <- ggplot(S, aes(cohort, hep, fill = cohort)) +
  geom_boxplot(width = .55, outlier.size = .3, linewidth = .3, colour = "grey30") +
  scale_fill_manual(values = rep(PAL[["light"]], 4), guide = "none") +
  labs(title = "Compositional spread", x = NULL, y = "Hepatocyte fraction") + th +
  theme(axis.text.x = element_text(size = 6.2))

mkS <- function(cb) {
  d <- S[S$cohort == cb, ]; r <- au$rho_hep[au$cohort == cb]
  ggplot(d, aes(hep, score)) + geom_point(size = .55, alpha = .55, colour = PAL[["neutral"]]) +
    geom_smooth(method = "lm", se = FALSE, linewidth = .45, colour = PAL[["disease"]]) +
    labs(title = sprintf("%s (rho = %.2f)", cb, r), x = "Hepatocyte fraction", y = "OXPHOS score") +
    th + theme(plot.title = element_text(size = 6.6, face = "bold"))
}
pC6 <- mkS("GSE159676"); pD6 <- mkS("GSE26566"); pE6 <- mkS("GSE32225"); pF6 <- mkS("GSE303271")

fig6 <- (pA6 | pB6) / (pC6 | pD6) / (pE6 | pF6) +
  plot_layout(heights = c(1.05, 1, 1), widths = c(1.25, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 9, face = "bold"))
save_fig(fig6, "Fig6_cross_cohort_v5", 180, 150, FD)

cat("saved Fig5_communication_v4 and Fig6_cross_cohort_v4\n")

## export individual panels
PD <- file.path(FD, "panels"); dir.create(PD, showWarnings = FALSE, recursive = TRUE)
save_panel(pA, "Fig5_A", 90, 75, "A", PD)
save_panel(pB, "Fig5_B", 90, 75, "B", PD)
save_panel(pC, "Fig5_C", 90, 75, "C", PD)
save_panel(pD, "Fig5_D", 90, 75, "D", PD)
save_panel(pE, "Fig5_E", 90, 75, "E", PD)
save_panel(pF, "Fig5_F", 90, 75, "F", PD)
save_panel(pA6, "Fig6_A", 100, 65, "A", PD)
save_panel(pB6, "Fig6_B", 80, 65, "B", PD)
save_panel(pC6, "Fig6_C", 90, 65, "C", PD)
save_panel(pD6, "Fig6_D", 90, 65, "D", PD)
save_panel(pE6, "Fig6_E", 90, 65, "E", PD)
save_panel(pF6, "Fig6_F", 90, 65, "F", PD)

