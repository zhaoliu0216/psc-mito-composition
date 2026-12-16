# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Figure 7: the interpretability audit (5 panels)
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr)})
source("00_palette.R")
RD <- RESULTS
FD <- FIGS
th <- theme_classic(base_size = 8) +
  theme(plot.title = element_text(size = 8, face = "bold"),
        axis.text = element_text(size = 6.5), legend.key.size = unit(.3, "cm"),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 7))

## A: workflow (text list, no boxes)
steps <- data.frame(
  y = c(4.0, 3.0, 2.0, 1.0),
  head = c("1   Composition dependence", "2   Sampling reliability",
           "3   Definition sensitivity", "Verdict"),
  body = c("rho with composition; re-test after adjustment",
           "agreement between repeat samples",
           "at least two gene-set definitions",
           "interpretable / composition-dominated / unreliable"))
pA <- ggplot(steps) +
  geom_hline(yintercept = c(4.5, 3.5, 2.5, 1.5, 0.5), colour = "grey85", linewidth = .25) +
  geom_text(aes(x = 0, y = y + .24, label = head), hjust = 0, size = 2.5, fontface = "bold") +
  geom_text(aes(x = 0, y = y - .22, label = body), hjust = 0, size = 2.0) +
  coord_cartesian(xlim = c(0, 1), ylim = c(.4, 4.7)) +
  theme_void() + labs(title = "The interpretability audit") +
  theme(plot.title = element_text(size = 8, face = "bold"))

## B: simulation
sim <- read.csv(file.path(RD, "U16_simulation_summary_v2.csv"))
sb <- sim %>%
  mutate(design = factor(design, levels = c("balanced", "confounded"),
                         labels = c("Balanced", "Confounded")),
         fp_raw = falsepos_raw, fp_adj = falsepos_adj) %>%
  filter(fold %in% c(1.0, 1.2, 1.5))
sb2 <- sb %>% select(design, fold, falsepos_raw, falsepos_adj) %>%
  pivot_longer(c(falsepos_raw, falsepos_adj), names_to = "score", values_to = "rate") %>%
  mutate(score = ifelse(score == "falsepos_raw", "Raw score", "Adjusted score"),
         fold = paste0("x", fold))
pB <- ggplot(sb2, aes(fold, rate, fill = score)) +
  geom_col(position = position_dodge(width = .7), width = .62) +
  geom_hline(yintercept = .05, linetype = 2, linewidth = .3, colour = "grey40") +
  facet_wrap(~design, nrow = 1) +
  scale_fill_manual(values = c(`Raw score` = PAL[["disease"]], `Adjusted score` = "#1ABC9C")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(title = "Simulation: injected effect",
       x = "Effect size in effector cells", y = "Fraction of cohorts P<0.05", fill = NULL) +
  th + theme(legend.position = "top", strip.text = element_text(size = 6.5))

## C: quadrant
au <- read.csv(file.path(RD, "U14_cross_cohort_audit.csv"))
pC <- ggplot(au, aes(rho_hep, rho_imm, label = cohort)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = .3) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = .3) +
  geom_point(size = 2.2, colour = PAL[["dark"]]) +
  ggrepel::geom_text_repel(size = 2.2, seed = 1) +
  coord_cartesian(xlim = c(-.6, .8), ylim = c(-.7, .6)) +
  labs(title = "Composition plane",
       x = "rho with hepatocyte fraction", y = "rho with immune score") + th

## D: raw versus adjusted P
u15 <- read.csv(file.path(RD, "U15_adjusted_contrasts.csv"))
dl <- u15 %>% select(cohort, P_raw, P_adj) %>% pivot_longer(-cohort) %>%
  mutate(name = ifelse(name == "P_raw", "Raw", "Adjusted"),
         cohort = factor(cohort, levels = rev(u15$cohort)))
pD <- ggplot(dl, aes(-log10(value), cohort, colour = name)) +
  geom_line(aes(group = cohort), colour = "grey75", linewidth = .4) +
  geom_point(size = 2) +
  geom_vline(xintercept = -log10(.05), linetype = 2, linewidth = .3, colour = "grey40") +
  scale_colour_manual(values = c(Raw = PAL[["disease"]], Adjusted = "#1ABC9C")) +
  labs(title = "Contrast before vs after adjustment", subtitle = "dashed: P = 0.05",
       x = "-log10 P", y = NULL, colour = NULL) + th

## E: robustness heatmap
u17 <- read.csv(file.path(RD, "U17_robustness_variants.csv"))
hm <- u17 %>% select(cohort, raw, adj_hep, adj_hepimm, rank_adj) %>%
  pivot_longer(-cohort) %>%
  mutate(logp = -log10(value), cohort = factor(cohort, levels = rev(u17$cohort)),
         name = factor(name, levels = c("raw","adj_hep","adj_hepimm","rank_adj"),
                       labels = c("raw","adj hep","adj hep+imm","rank adj")))
pE <- ggplot(hm, aes(name, cohort, fill = logp)) +
  geom_tile(colour = "white", linewidth = .5) +
  geom_text(aes(label = ifelse(value < 0.001, "<0.001", sprintf("%.3f", value))), size = 1.9) +
  scale_fill_gradient(low = "#F4F6F7", high = PAL[["hsc"]], name = "-log10 P") +
  labs(title = "Robustness of the audit", x = NULL, y = NULL) + th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6))

## F: random-gene-set null
png <- read.csv(file.path(RD, "U17_random_null.csv"))$p_random
null_df <- data.frame(p = png)
obs_df <- data.frame(
  p = c(0.18, 0.045, 0.014),
  lab = c("159676 adj 0.18", "26566 NNLS 0.045", "26566 markers 0.014"),
  col = c("#1ABC9C", PAL[["cholangio"]], PAL[["disease"]]))
pF <- ggplot(null_df, aes(p)) +
  geom_histogram(bins = 40, fill = "grey70", colour = "white", linewidth = .2) +
  geom_vline(xintercept = .05, linetype = 2, linewidth = .3, colour = "grey30") +
  geom_vline(data = obs_df, aes(xintercept = p, colour = lab), linewidth = .6) +
  scale_colour_manual(values = setNames(obs_df$col, obs_df$lab), name = NULL) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(title = "Null distribution from 200 random gene sets",
       subtitle = "dashed: nominal P = 0.05", x = "P value after adjustment", y = "Random sets") +
  th + theme(legend.position = c(.99, .96), legend.justification = c(1, 1),
             legend.background = element_rect(fill = alpha("white", .8), colour = NA),
             legend.key.size = unit(.22, "cm"),
             plot.subtitle = element_text(size = 6, colour = "grey35"))

fig7 <- (pA) / (pB | pC) / (pD | pE) / pF +
  plot_layout(heights = c(.5, 1, 1, .62)) + plot_annotation(tag_levels = "A")
save_fig(fig7, "Fig7_audit_v2", 180, 210, FD)

cat("saved Fig7_audit with panel F\n")

## export individual panels
PD <- file.path(FD, "panels"); dir.create(PD, showWarnings = FALSE, recursive = TRUE)
save_panel(pA, "Fig7_A", 180, 55, "A", PD)
save_panel(pB, "Fig7_B", 90, 75, "B", PD)
save_panel(pC, "Fig7_C", 90, 75, "C", PD)
save_panel(pD, "Fig7_D", 90, 70, "D", PD)
save_panel(pE, "Fig7_E", 90, 70, "E", PD)
save_panel(pF, "Fig7_F", 180, 65, "F", PD)

