# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Fig S1: study design (four questions + audit) — base graphics
FD <- FIGS

draw <- function() {
  par(mar=c(0.2,0.2,0.2,0.2), xpd=NA)
  plot.new(); plot.window(xlim=c(0,100), ylim=c(0,100))
  bx <- function(x0,x1,y0,y1,col="#F4F6F8") rect(x0,y0,x1,y1,col=col,border="grey45",lwd=.8)
  ar <- function(x0,y0,x1,y1) arrows(x0,y0,x1,y1,length=.06,lwd=.8,col="grey35")

  ## data sources
  bx(1,32,68,97); bx(34.5,65.5,68,97); bx(68,99,68,97)
  text(16.5,92,"Bulk liver",font=2,cex=.9); text(16.5,86,"GSE159676",cex=.8)
  text(16.5,79,"6 PSC donors x 2 biopsies\n6 normal; 15 disease controls",cex=.55)
  text(50,92,"Cholangiocarcinoma",font=2,cex=.9); text(50,86,"GSE26566 / GSE32225",cex=.8)
  text(50,79,"104 CCA vs 59 surrounding\n149 ICC vs 6 normal duct",cex=.55)
  text(83.5,92,"Single cell and spatial",font=2,cex=.9); text(83.5,86,"GSE247128 / GSE243981",cex=.8)
  text(83.5,79,"8 PSC livers, 39,330 cells\n4 + 4 Visium sections",cex=.55)

  ## four questions
  qx <- c(1, 25.5, 50, 74.5); qw <- c(22.5, 22.5, 22.5, 24.5)
  for (i in 1:4) bx(qx[i], qx[i] + qw[i], 40, 64, "#FDF2E9")
  qc <- qx + qw/2
  text(qc[1],58,"1. What does the\nscore measure?",font=2,cex=.66)
  text(qc[1],45,"score vs hepatocyte\nfraction; mediation",cex=.5)
  text(qc[2],58,"2. Is a small\npanel stable?",font=2,cex=.66)
  text(qc[2],45,"repeat biopsies;\nrandom four-gene sets",cex=.5)
  text(qc[3],58,"3. Where is\nOXPHOS activity?",font=2,cex=.66)
  text(qc[3],45,"lineage restriction;\nspatial co-localisation",cex=.5)
  text(qc[4],58,"4. Can it become\na procedure?",font=2,cex=.66)
  text(qc[4],45,"composition adjustment;\nreporting standard",cex=.5)

  ar(16.5,67,16.5,65); ar(50,67,50,65); ar(83.5,67,83.5,65)
  for (x in qc) ar(x,39,x,31)

  ## conclusion
  bx(6,94,6,29,"#EAF2F8")
  text(50,23,"Bulk mitochondrial scores report tissue composition, and a small panel is unstable",font=2,cex=.82)
  text(50,17.5,"OXPHOS activity is highest in cholangiocytes and HSC, organised around fibroductular niches",cex=.6)
  text(50,11.5,"The dependence on composition is testable: audit in Fig 7, reporting standard in Table 1",cex=.6,font=3)
}
pdf(file.path(FD,"FigS1_design.pdf"), width=180/25.4, height=92/25.4); draw(); dev.off()
png(file.path(FD,"FigS1_design.png"), width=180/25.4, height=92/25.4, units="in", res=300); draw(); dev.off()
cat("saved\n")
