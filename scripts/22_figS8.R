# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Fig S8: robustness to the OXPHOS gene-set definition
tab <- read.csv("D:/DSH-home/B-我的资料/PSC手稿/26.12重建/02_结果/U8_geneset_robustness.csv")
FD <- FIGS
nm <- c("GeneCards", "KEGG OXPHOS", "Reactome RET", "TCA+RET")

draw <- function() {
  par(mfrow=c(1,2), mar=c(5.6,4.6,2.2,0.8), las=1, cex.axis=.8)
  bp <- as.vector(barplot(tab$rho_hepatocyte, col="#2E86C1", ylim=c(0,1), names.arg=FALSE,
                          ylab="rho with hepatocyte fraction", main="Composition tracking", cex.main=1))
  text(bp, -0.03, nm, xpd=TRUE, cex=.62, srt=40, adj=c(1,1))
  abline(h=0, col="grey60")
  text(bp, tab$rho_hepatocyte+0.05, round(tab$rho_hepatocyte,2), cex=.75)
  bp2 <- as.vector(barplot(tab$AUC_GSE26566, col="#C0392B", ylim=c(0,1), names.arg=FALSE,
                           ylab="AUC (tumour vs surrounding)", main="Tumour contrast", cex.main=1))
  text(bp2, -0.03, nm, xpd=TRUE, cex=.62, srt=40, adj=c(1,1))
  abline(h=0.5, lty=2, col="grey50")
  text(bp2, tab$AUC_GSE26566+0.05, round(tab$AUC_GSE26566,2), cex=.75)
}
pdf(file.path(FD,"FigS8_geneset_robustness.pdf"), width=6.8, height=3.6); draw(); dev.off()
png(file.path(FD,"FigS8_geneset_robustness.png"), width=6.8, height=3.6, units="in", res=300); draw(); dev.off()
cat("saved\n")
