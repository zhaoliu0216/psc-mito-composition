# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Figures 4 (upgraded), 5 (communication) and 6 (cross-cohort audit) -- revised
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr)})
source("00_palette.R")
RD <- RESULTS
FD <- FIGS
th <- theme_classic(base_size = 8) +
  theme(plot.title = element_text(size = 8, face = "bold"),
        axis.text = element_text(size = 6.5), legend.key.size = unit(.3, "cm"),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 7))

## ---------------- Fig 4 ----------------
mor <- read.csv(file.path(RD, "U12_spatial_moran.csv"))
lab_map <- c(GSM7845914 = "PSC-1", GSM7845915 = "PSC-2", GSM7845916 = "PSC-3", GSM7845917 = "PSC-4",
             GSM7697868 = "N-1", GSM7697869 = "N-2", GSM7697870 = "N-3", GSM7697871 = "N-4")
mor$section_lab <- unname(lab_map[mor$section])
ord <- mor$section[order(mor$group, mor$I_HSC)]
mor$section <- factor(mor$section, levels = ord)
m_lab <- setNames(mor$section_lab, as.character(mor$section))
long <- mor %>%
  select(section, section_lab, group, I_HSC, I_CHO) %>%
  pivot_longer(c(I_HSC, I_CHO), names_to = "set", values_to = "I") %>%
  mutate(set = ifelse(set == "I_HSC", "HSC", "Cholangiocyte"))
pA <- ggplot(long, aes(section_lab, I, colour = group, shape = set)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) +
  geom_point(size = 1.7, position = position_dodge(width = .45)) +
  scale_colour_manual(values = c(PSC = "#B03A2E", Normal = "#2E86C1")) +
  scale_shape_manual(values = c(16, 17)) +
  labs(title = "Bivariate Moran's I", x = NULL, y = "Moran's I", shape = NULL, colour = NULL) +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6))

prof <- read.csv(file.path(RD, "U12_distance_profiles.csv"))
prof <- prof[prof$bin <= 5, ]                     # keep 0-300 um
prof2 <- prof %>% group_by(group, bin, dist_mid) %>%
  summarise(mean = mean(mean), se = sd(mean) / sqrt(n()), n = n(), .groups = "drop") %>%
  filter(n >= 2)
pB <- ggplot(prof2, aes(dist_mid, mean, colour = group, fill = group)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = .3) +
  geom_line(data = prof, aes(dist_mid, mean, group = section), linewidth = .18, alpha = .35) +
  geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = .18, colour = NA) +
  geom_line(linewidth = .7) + geom_point(size = 1.1) +
  scale_colour_manual(values = PAL_GROUP) +
  scale_fill_manual(values = PAL_GROUP) +
  scale_x_continuous(breaks = c(25, 75, 125, 175, 250)) +
  labs(title = "Distance to fibroductular niche", x = "Distance (um)", y = "OXPHOS score (z)") +
  th + theme(legend.position = "none")

maps <- read.csv(file.path(RD, "U12_maps.csv"))
rng_s <- range(maps$score); rng_h <- range(maps$hsc)
mk <- function(sec, val, ttl, lim) {
  d <- maps[maps$section == sec, ]
  ggplot(d, aes(col, -row, colour = .data[[val]])) + geom_point(size = .5) +
    scale_colour_viridis_c(option = "magma", limits = lim, name = NULL) + coord_fixed() +
    theme_void(base_size = 8) +
    theme(legend.position = "right", legend.key.height = unit(.35, "cm"),
          legend.key.width = unit(.18, "cm"), legend.text = element_text(size = 5.5),
          plot.title = element_text(size = 7, face = "bold")) + labs(title = ttl)
}
pC <- mk("GSM7845917", "score", "PSC: OXPHOS", rng_s)
pD <- mk("GSM7845917", "hsc",   "PSC: HSC",    rng_h)
pE <- mk("GSM7697871", "score", "Normal: OXPHOS", rng_s)
pF <- mk("GSM7697871", "hsc",   "Normal: HSC",    rng_h)

fig4 <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_layout(heights = c(1, 1, 1)) + plot_annotation(tag_levels = "A")
save_fig(fig4, "Fig4_spatial_v5", 180, 210, FD)


## ---------------- Fig 5 ----------------
tot <- read.csv(file.path(RD, "U13_lr_totals.csv"))
tot$cell_type <- factor(tot$cell_type, levels = tot$cell_type[order(tot$outgoing)])
tl <- tot %>% select(cell_type, outgoing, incoming) %>% pivot_longer(-cell_type)
tl$highlight <- tl$cell_type %in% c("HSC", "Cholangiocyte")
p5a <- ggplot(tl, aes(value, cell_type, fill = name, alpha = highlight)) +
  geom_col(position = position_dodge(width = .7), width = .65) +
  scale_fill_manual(values = c(outgoing = "#7D3C98", incoming = "#AEB6BF")) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = .55), guide = "none") +
  labs(title = "Signalling strength", x = "Total interaction score", y = NULL, fill = NULL) + th

lr <- read.csv(file.path(RD, "U13_lr_interactions_999.csv"))
top <- lr %>% filter(padj < 0.05, sender %in% c("HSC", "Cholangiocyte")) %>%
  arrange(desc(score)) %>% head(16) %>%
  mutate(receiver = factor(receiver, levels = rev(unique(receiver[order(score)]))))
p5b <- ggplot(top, aes(pair, receiver, size = score, colour = sender)) +
  geom_point() +
  scale_colour_manual(values = c(HSC = "#7D3C98", Cholangiocyte = "#CA6F1E")) +
  scale_size_continuous(range = c(.6, 4.2), name = "score") +
  labs(title = "Niche ligand-receptor pairs", x = NULL, y = NULL) + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6))

fig5 <- (p5a | p5b) + plot_layout(widths = c(1, 1.35)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FD, "Fig5_communication_v2.pdf"), fig5, width = 7.6, height = 3.9)
ggsave(file.path(FD, "Fig5_communication_v2.png"), fig5, width = 7.6, height = 3.9, dpi = 300)

## ---------------- Fig 6 ----------------
au <- read.csv(file.path(RD, "U14_cross_cohort_audit.csv"))
au$cohort <- factor(au$cohort, levels = au$cohort)
au$label <- paste0(au$cohort, "  (n=", au$n, ")\n", au$context)
dl <- au %>% select(cohort, label, rho_hep, rho_imm) %>%
  pivot_longer(c(rho_hep, rho_imm), names_to = "compartment", values_to = "rho") %>%
  mutate(compartment = ifelse(compartment == "rho_hep", "Hepatocyte", "Immune"))
pub <- data.frame(rho = 0.79, label = au$label[au$cohort == "GSE159676"])
p6 <- ggplot(dl, aes(rho, label)) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = .35, linetype = 2) +
  geom_line(aes(group = label), colour = "grey70", linewidth = .5) +
  geom_point(aes(colour = compartment), size = 2) +
  geom_point(data = pub, aes(rho, label), shape = 21, size = 2.1, colour = "grey30", fill = NA) +
  scale_colour_manual(values = c(Hepatocyte = "#1E8449", Immune = "#B03A2E")) +
  labs(title = "OXPHOS score versus composition across four cohorts",
       subtitle = "open circle: GSE159676 with the published deconvolution",
       x = "Spearman rho with OXPHOS score", y = NULL, colour = NULL) + th +
  theme(plot.subtitle = element_text(size = 6.5, colour = "grey35"))
ggsave(file.path(FD, "Fig6_cross_cohort_v2.pdf"), p6, width = 5.6, height = 3.2)
ggsave(file.path(FD, "Fig6_cross_cohort_v2.png"), p6, width = 5.6, height = 3.2, dpi = 300)

cat("saved v2/v3 figures\n")

## export individual panels
PD <- file.path(FD, "panels"); dir.create(PD, showWarnings = FALSE, recursive = TRUE)
save_panel(pA, "Fig4_A", 90, 65, "A", PD)
save_panel(pB, "Fig4_B", 90, 65, "B", PD)
save_panel(pC, "Fig4_C", 90, 80, "C", PD)
save_panel(pD, "Fig4_D", 90, 80, "D", PD)
save_panel(pE, "Fig4_E", 90, 80, "E", PD)
save_panel(pF, "Fig4_F", 90, 80, "F", PD)

