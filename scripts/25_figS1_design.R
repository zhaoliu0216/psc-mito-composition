# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Fig S1: study design (standalone, base graphics)
FD <- FIGS

draw <- function() {
  par(mar=c(0.2,0.2,0.2,0.2), xpd=NA)
  plot.new(); plot.window(xlim=c(0,100), ylim=c(0,100))
  bx <- function(x0,x1,y0,y1,col="#F4F6F8") rect(x0,y0,x1,y1,col=col,border="grey45",lwd=.8)
  ar <- function(x0,y0,x1,y1) arrows(x0,y0,x1,y1,length=.06,lwd=.8,col="grey35")

  bx(1,32,68,97); bx(34.5,65.5,68,97); bx(68,99,68,97)
  text(16.5,92,"Bulk liver",font=2,cex=.9); text(16.5,86,"GSE159676",cex=.8)
  text(16.5,79,"6 PSC donors x 2 biopsies\n6 normal; 15 disease controls",cex=.55)
  text(50,92,"Cholangiocarcinoma",font=2,cex=.9); text(50,86,"GSE26566 / GSE32225",cex=.8)
  text(50,79,"104 CCA vs 59 surrounding\n149 ICC vs 6 normal duct",cex=.55)
  text(83.5,92,"Single cell and spatial",font=2,cex=.9); text(83.5,86,"GSE247128 / GSE243981",cex=.8)
  text(83.5,79,"8 PSC livers, 39,330 cells\n4 + 4 Visium sections",cex=.55)

  bx(1,32,40,64,"#FDF2E9"); bx(34.5,65.5,40,64,"#FDF2E9"); bx(68,99,40,64,"#FDF2E9")
  text(16.5,58,"1. What does the score\nmeasure?",font=2,cex=.72)
  text(16.5,45,"score vs hepatocyte fraction;\nmediation",cex=.55)
  text(50,58,"2. Is a small panel\nstable?",font=2,cex=.72)
  text(50,45,"repeat biopsies;\nrandom four-gene sets",cex=.55)
  text(83.5,58,"3. Where is OXPHOS\nactivity?",font=2,cex=.72)
  text(83.5,45,"lineage restriction;\nspatial co-localisation",cex=.55)

  ar(16.5,67,16.5,65); ar(50,67,50,65); ar(83.5,67,83.5,65)
  ar(16.5,39,16.5,31); ar(50,39,50,31); ar(83.5,39,83.5,31)

  bx(6,94,6,29,"#EAF2F8")
  text(50,23,"Bulk mitochondrial scores in PSC report tissue composition,",font=2,cex=.85)
  text(50,17.5,"and a small gene panel is unstable across repeat biopsies",font=2,cex=.85)
  text(50,10.5,"OXPHOS activity is highest in cholangiocytes and HSC and, in PSC, organised around fibroductular niches",cex=.55)
}
pdf(file.path(FD,"FigS1_design.pdf"), width=7.2, height=3.6); draw(); dev.off()
png(file.path(FD,"FigS1_design.png"), width=7.2, height=3.6, units="in", res=300); draw(); dev.off()
cat("saved\n")
