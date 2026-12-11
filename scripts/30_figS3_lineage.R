# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Fig S3: the four-gene score is not explained by any single lineage fraction
suppressPackageStartupMessages({library(ggplot2)})
RD <- RESULTS
FD <- FIGS
d <- read.csv(file.path(RD, "U3_correlations.csv"), stringsAsFactors = FALSE)
names(d)[2:3] <- c("four_gene", "pathway")
library(reshape2)
m <- melt(d, id.vars = "cell_type")
m$variable <- factor(m$variable, levels=c("four_gene","pathway"),
                     labels=c("Four-gene score","OXPHOS pathway score"))
p <- ggplot(m, aes(reorder(cell_type, value), value, fill=variable)) +
  geom_col(position=position_dodge(width=.72), width=.68) +
  geom_hline(yintercept=c(-0.24,0.24), linetype=2, colour="grey50") +
  geom_hline(yintercept=0, colour="grey30", linewidth=.3) +
  scale_fill_manual(values=c("Four-gene score"="#C0392B","OXPHOS pathway score"="#2E86C1")) +
  coord_flip() + labs(title="Score versus deconvoluted lineage fraction",
                      x=NULL, y="Spearman rho") +
  theme_classic(base_size=8) +
  theme(legend.position=c(.98,.06), legend.justification=c(1,0), legend.title=element_blank(),
        legend.key.size=unit(.3,"cm"), legend.text=element_text(size=6.5),
        plot.title=element_text(size=8,face="bold"))
ggsave(file.path(FD,"FigS3_lineage_correlation.pdf"), p, width=6.2, height=3.4)
ggsave(file.path(FD,"FigS3_lineage_correlation.png"), p, width=6.2, height=3.4, dpi=300)
cat("saved\n")
