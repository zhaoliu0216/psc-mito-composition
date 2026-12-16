# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Fig S5: robustness to the OXPHOS gene-set definition (rho + independent-cohort AUC)
source("00_palette.R")
tab <- read.csv("D:/DSH-home/B-我的资料/PSC手稿/26.12重建/02_结果/U8_geneset_robustness.csv")
FD <- FIGS
nm <- c("GeneCards", "KEGG OXPHOS", "Reactome RET", "TCA+RET")

draw <- function() {
  par(mfrow=c(1,2), mar=c(5.4,4.6,2.4,0.8), las=1, cex.axis=.8)
  bp <- as.vector(barplot(tab$rho_hepatocyte, col=PAL[["hepatocyte"]], ylim=c(0,1), names.arg=FALSE,
                          ylab="rho with hepatocyte fraction", main="Composition tracking", cex.main=1))
  text(bp, -0.03, nm, xpd=TRUE, cex=.62, srt=35, adj=c(1,1))
  abline(h=0, col="grey60")
  text(bp, tab$rho_hepatocyte+0.05, round(tab$rho_hepatocyte,2), cex=.75)
  mtext("A", side=3, adj=-0.18, line=1.2, cex=1.1, font=2)

  bp2 <- as.vector(barplot(tab$AUC_GSE32225, col=PAL[["disease"]], ylim=c(0,1), names.arg=FALSE,
                           ylab="AUC (tumour vs normal duct)", main="Independent cohort (GSE32225)", cex.main=1))
  text(bp2, -0.03, nm, xpd=TRUE, cex=.62, srt=35, adj=c(1,1))
  abline(h=0.5, lty=2, col="grey50")
  text(bp2, tab$AUC_GSE32225+0.05, round(tab$AUC_GSE32225,2), cex=.75)
  mtext("B", side=3, adj=-0.18, line=1.2, cex=1.1, font=2)
}
pdf(file.path(FD,"FigS5_geneset_robustness.pdf"), width=180/25.4, height=92/25.4); draw(); dev.off()
png(file.path(FD,"FigS5_geneset_robustness.png"), width=180/25.4, height=92/25.4, units="in", res=300); draw(); dev.off()
cat("saved\n")
