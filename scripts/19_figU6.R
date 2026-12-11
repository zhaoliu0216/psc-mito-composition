# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Supplementary figure: distribution of across-biopsy agreement for random 4-gene sets
rnd <- read.csv(U6_RAND)$r
tab <- read.csv(U6_SETS)
FD <- FIGS

pdf(file.path(FD,"FigS_panel_generalizability.pdf"), width=5.2, height=3.4)
par(mar=c(4,4,2.5,1), las=1)
hist(rnd, breaks=40, col="grey85", border="white", main="Agreement between repeat biopsies",
     xlab="Pearson r (biopsy a vs b)", ylab="Random 4-gene sets", xlim=c(-1,1), ylim=c(0, 55))
abline(v=tab$r[1], col="#C0392B", lwd=2)
abline(v=tab$r[2], col="#E67E22", lwd=2, lty=2)
abline(v=tab$r[3], col="#2E86C1", lwd=2, lty=3)
legend("topleft", bty="n", cex=.62, lwd=2, lty=c(1,2,3),
       col=c("#C0392B","#E67E22","#2E86C1"),
       legend=c(sprintf("4-gene panel (r = %.2f)", tab$r[1]),
                sprintf("Gindin 20-gene (r = %.2f)", tab$r[2]),
                sprintf("OXPHOS 385-gene (r = %.2f)", tab$r[3])))
dev.off()
png(file.path(FD,"FigS_panel_generalizability.png"), width=5.2, height=3.4, units="in", res=300)
par(mar=c(4,4,2.5,1), las=1)
hist(rnd, breaks=40, col="grey85", border="white", main="Agreement between repeat biopsies",
     xlab="Pearson r (biopsy a vs b)", ylab="Random 4-gene sets", xlim=c(-1,1), ylim=c(0, 55))
abline(v=tab$r[1], col="#C0392B", lwd=2)
abline(v=tab$r[2], col="#E67E22", lwd=2, lty=2)
abline(v=tab$r[3], col="#2E86C1", lwd=2, lty=3)
legend("topleft", bty="n", cex=.62, lwd=2, lty=c(1,2,3),
       col=c("#C0392B","#E67E22","#2E86C1"),
       legend=c(sprintf("4-gene panel (r = %.2f)", tab$r[1]),
                sprintf("Gindin 20-gene (r = %.2f)", tab$r[2]),
                sprintf("OXPHOS 385-gene (r = %.2f)", tab$r[3])))
dev.off()
cat("saved\n")
