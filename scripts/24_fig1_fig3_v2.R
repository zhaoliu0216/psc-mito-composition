# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Fig 1 (design + bulk composition + ROC) and Fig 3 (panel failure) — v2 layout
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(pROC)})
set.seed(20261210)
theme_set(theme_classic(base_size = 8) +
          theme(plot.title = element_text(size = 8, face = "bold"),
                axis.title = element_text(size = 7.5),
                legend.position = "none"))

E  <- RAW_INPUT
OP <- OPRG_FILE
T4 <- T4_FILE
RD <- RESULTS
FD <- FIGS
G  <- c("COX5A","PSAP","THBS1","COX8A")

## ---------------- data ----------------
x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
ii <- which(m>100); m[ii] <- log2(m[ii]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])
lines <- readLines(file.path(E,"GSE159676_series_matrix.txt"), warn=FALSE)
cond <- gsub('"','',strsplit(lines[startsWith(lines,"!Sample_characteristics_ch1")][1],"\t")[[1]][-1])
cond <- gsub("condition: ","",cond)
tab_i <- grep("^!series_matrix_table_begin", lines)[1]+1
gsm <- gsub('"','',strsplit(lines[tab_i],"\t")[[1]][-1]); grp <- setNames(cond, gsm)
oprg_all <- unique(trimws(read.csv(OP, stringsAsFactors=FALSE)[[1]]))
oprg <- oprg_all[oprg_all %in% rownames(rs)]
sp <- colMeans(t(scale(t(rs[oprg,]))), na.rm=TRUE)
s4 <- colMeans(t(scale(t(rs[G,]))))
t4 <- read.csv(T4, row.names=1); t4 <- t4[intersect(rownames(t4), colnames(rs)), ]
dfd <- data.frame(hep=t4$Hepatocyte, hsc=t4$HSC_Fibroblast, sp=sp[rownames(t4)], s4=s4[rownames(t4)],
                  grp=grp[rownames(t4)])
short <- c("Primary sclerosing cholangitis"="PSC","Liver tissue healthy"="Healthy",
           "Non alcoholic steatohepatitis"="NASH","Primary biliary cirrhosis"="PBC",
           "Autoimmune hepatitis"="AIH","Haemochromatosis"="HH","Alcohol related"="ALD")
dfd$grp <- factor(ifelse(is.na(short[dfd$grp]),"Other",short[dfd$grp]),
                  levels=c("Healthy","PSC","NASH","PBC","AIH","HH","ALD","Other"))
pal <- c(Healthy="#2E86C1",PSC="#C0392B",NASH="#8E44AD",PBC="#16A085",AIH="#D35400",
         HH="#7F8C8D",ALD="#34495E",Other="#BDC3C7")

## mediation at donor level
psc_rows <- which(dfd$grp=="PSC"); ctrl_rows <- which(dfd$grp=="Healthy")
spd <- sapply(1:6, function(i) mean(dfd$sp[psc_rows[c(i,i+6)]]))
hepd <- sapply(1:6, function(i) mean(dfd$hep[psc_rows[c(i,i+6)]]))
dm <- data.frame(y=as.numeric(scale(c(spd, dfd$sp[ctrl_rows]))),
                 x=c(rep(1,6),rep(0,6)),
                 M=as.numeric(scale(c(hepd, dfd$hep[ctrl_rows]))))
c_tot <- coef(lm(y~x,dm))[2]; c_dir <- coef(lm(y~x+M,dm))[2]; prop <- (c_tot-c_dir)/c_tot

## external cohorts
loadc <- function(nm) {
  g <- read.csv(file.path(RD,paste0(nm,"_expr.csv")), check.names=FALSE, row.names=1)
  mm <- log2(pmax(as.matrix(g),1))
  mt <- read.csv(file.path(RD,paste0(nm,"_meta.csv")), row.names=1)
  gg <- setNames(as.character(mt$group), rownames(mt))[colnames(mm)]
  list(m=mm, g=gg)
}
d66 <- loadc("GSE26566"); sel <- d66$g %in% c("CCA","Surrounding")
m66 <- d66$m[,sel]; g66 <- d66$g[sel]; y66 <- as.integer(g66=="CCA")
ko <- intersect(oprg_all, rownames(m66)); po <- colMeans(t(scale(t(m66[ko,]))), na.rm=TRUE)
p4 <- colMeans(t(scale(t(m66[G,]))))
r4 <- roc(y66, p4, quiet=TRUE, direction="<"); ro <- roc(y66, po, quiet=TRUE, direction="<")
d25 <- loadc("GSE32225"); y25 <- as.integer(d25$g=="ICC")
p4b <- colMeans(t(scale(t(d25$m[G,])))); r25 <- roc(y25, p4b, quiet=TRUE, direction="<")

## ---------------- design panel ----------------
box <- function(x0,x1,y0,y1,lab,col="#F4F6F8",cex=2.1) annotate("rect",xmin=x0,xmax=x1,ymin=y0,ymax=y1,
             fill=col,colour="grey40",linewidth=.3)
pD <- ggplot() + xlim(0,100) + ylim(0,100) +
  box(1,30,66,92,"") + annotate("text",x=15.5,y=86,label="Bulk liver (GSE159676)",size=2.4,fontface="bold") +
  annotate("text",x=15.5,y=78,label="6 PSC donors x 2 biopsies",size=2.1) +
  annotate("text",x=15.5,y=72,label="6 normal; 15 disease controls",size=2.1) +
  box(35,64,66,92,"") + annotate("text",x=49.5,y=86,label="Cholangiocarcinoma",size=2.4,fontface="bold") +
  annotate("text",x=49.5,y=78,label="GSE26566 (104 vs 59)",size=2.1) +
  annotate("text",x=49.5,y=72,label="GSE32225 (149 vs 6)",size=2.1) +
  box(69,99,66,92,"") + annotate("text",x=84,y=86,label="Single cell + spatial",size=2.4,fontface="bold") +
  annotate("text",x=84,y=78,label="GSE247128 (8 PSC, 39,330 cells)",size=2.1) +
  annotate("text",x=84,y=72,label="GSE243981/240429 (4+4 sections)",size=2.1) +
  box(1,30,36,58,"", "#FDF2E9") + annotate("text",x=15.5,y=51,label="1. What does bulk measure?",size=2.2,fontface="bold") +
  annotate("text",x=15.5,y=43,label="score vs hepatocyte fraction",size=2.0) +
  box(35,64,36,58,"","#FDF2E9") + annotate("text",x=49.5,y=51,label="2. Is the panel stable?",size=2.2,fontface="bold") +
  annotate("text",x=49.5,y=43,label="repeat biopsies; random sets",size=2.0) +
  box(69,99,36,58,"","#FDF2E9") + annotate("text",x=84,y=51,label="3. Where is OXPHOS?",size=2.2,fontface="bold") +
  annotate("text",x=84,y=43,label="lineage and tissue position",size=2.0) +
  box(20,80,4,26,"","#EAF2F8") + annotate("text",x=50,y=19,label="Bulk mitochondrial scores in PSC report tissue composition,",size=2.3,fontface="bold") +
  annotate("text",x=50,y=11,label="while OXPHOS activity is organised around fibroductular niches",size=2.3,fontface="bold") +
  annotate("segment",x=15.5,xend=15.5,y=66,yend=58,arrow=arrow(length=unit(.08,"cm")),linewidth=.3) +
  annotate("segment",x=49.5,xend=49.5,y=66,yend=58,arrow=arrow(length=unit(.08,"cm")),linewidth=.3) +
  annotate("segment",x=84,xend=84,y=66,yend=58,arrow=arrow(length=unit(.08,"cm")),linewidth=.3) +
  theme_void()

## ---------------- bulk panels ----------------
pA <- ggplot(dfd, aes(hep, sp)) + geom_point(aes(colour=grp), size=1.5, alpha=.85) +
  geom_smooth(method="lm", se=TRUE, colour="black", linewidth=.5) +
  scale_colour_manual(values=pal) +
  labs(title=sprintf("OXPHOS score vs hepatocyte fraction (rho = %.2f)", cor(dfd$hep, dfd$sp, method="spearman")),
       x="Hepatocyte fraction", y="OXPHOS score (z)") +
  theme(legend.position=c(.02,.98), legend.justification=c(0,1), legend.title=element_blank(),
        legend.key.size=unit(.28,"cm"), legend.text=element_text(size=5.5))
pB <- ggplot(dfd, aes(hep, s4)) + geom_point(aes(colour=grp), size=1.5, alpha=.85) +
  geom_smooth(method="lm", se=TRUE, colour="black", linewidth=.5) +
  scale_colour_manual(values=pal) +
  labs(title=sprintf("Four-gene score vs hepatocyte fraction (rho = %.2f)", cor(dfd$hep, dfd$s4, method="spearman")),
       x="Hepatocyte fraction", y="Four-gene score (z)")
pC <- ggplot(dfd, aes(reorder(grp, sp, FUN=median), sp, fill=grp)) +
  geom_boxplot(outlier.size=.4, linewidth=.25) + geom_jitter(width=.14, size=.6, alpha=.6) +
  scale_fill_manual(values=pal) + labs(title="OXPHOS score by diagnosis", x=NULL, y="OXPHOS score (z)") +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=6))
pDm <- ggplot(data.frame(k="Hepatocyte-mediated\nshare of PSC effect", v=prop), aes(k,v)) +
  geom_col(fill="#2E86C1", width=.45) + geom_text(aes(label=sprintf("%.0f%%",100*v)), vjust=-.4, size=2.6) +
  labs(title="Mediation (donor level)", x=NULL, y="Mediated proportion") + ylim(0,1) +
  theme(axis.text.x=element_text(size=6))
pE <- ggplot(data.frame(k=c("Four-gene\nscore","OXPHOS\npathway"), v=c(as.numeric(r4$auc), as.numeric(ro$auc))), aes(k,v)) +
  geom_col(fill=c("#C0392B","#2E86C1"), width=.55) + geom_hline(yintercept=.5, linetype=2, colour="grey50") +
  geom_text(aes(label=round(v,3)), vjust=-.4, size=2.4) +
  labs(title="GSE26566: tumour vs surrounding", x=NULL, y="AUC") + ylim(0,1) +
  theme(axis.text.x=element_text(size=6))
pF <- ggplot() +
  geom_line(aes(x=1-r4$specificities, y=r4$sensitivities), colour="#C0392B", linewidth=.7) +
  geom_line(aes(x=1-ro$specificities, y=ro$sensitivities), colour="#2E86C1", linewidth=.7, linetype=2) +
  geom_abline(slope=1, intercept=0, linetype=3, colour="grey70") + coord_equal(xlim=c(0,1), ylim=c(0,1)) +
  labs(title="ROC (GSE26566)", x="1 - specificity", y="Sensitivity") +
  annotate("text", x=.03, y=.97, hjust=0, label=sprintf("four-gene panel  %.2f", as.numeric(r4$auc)), size=2.2, colour="#C0392B") +
  annotate("text", x=.03, y=.89, hjust=0, label=sprintf("OXPHOS pathway  %.2f", as.numeric(ro$auc)), size=2.2, colour="#2E86C1")

fig1 <- ((pA | pB) / (pC | pDm) / (pE | pF)) + plot_annotation(tag_levels="A")
ggsave(file.path(FD,"Fig1_measurement.pdf"), fig1, width=7.2, height=7.6)
ggsave(file.path(FD,"Fig1_measurement.png"), fig1, width=7.2, height=7.6, dpi=300)

## ---------------- Fig 3 ----------------
psc_cols <- colnames(rs)[14:25]
s12 <- colMeans(t(scale(t(rs[G, psc_cols]))))
ab <- data.frame(a=s12[1:6], b=s12[7:12])
rab <- cor(ab$a, ab$b)
p3A <- ggplot(ab, aes(a,b)) + geom_point(size=1.8, colour="#C0392B") +
  geom_smooth(method="lm", se=FALSE, colour="black", linewidth=.4) +
  geom_abline(slope=1, intercept=0, linetype=2, colour="grey50") + coord_equal(xlim=c(-2,2), ylim=c(-2,2)) +
  labs(title=sprintf("Two biopsies, same donor: r = %.2f", rab), x="score, biopsy a", y="score, biopsy b")
gen_r <- c(COX5A=cor(rs["COX5A",psc_cols][1:6], rs["COX5A",psc_cols][7:12]),
           PSAP=cor(rs["PSAP",psc_cols][1:6], rs["PSAP",psc_cols][7:12]),
           THBS1=cor(rs["THBS1",psc_cols][1:6], rs["THBS1",psc_cols][7:12]),
           COX8A=cor(rs["COX8A",psc_cols][1:6], rs["COX8A",psc_cols][7:12]))
gr <- data.frame(g=c(names(gen_r),"4-gene score"), r=c(gen_r, rab))
p3B <- ggplot(gr, aes(reorder(g,r), r)) + geom_col(fill="#E67E22", width=.6) + geom_hline(yintercept=0) +
  labs(title="Gene-level agreement", x=NULL, y="Pearson r") +
  theme(axis.text.x=element_text(angle=30, hjust=1, size=6))
sdv <- apply(rs[G, psc_cols],1,sd); pct <- ecdf(apply(rs[,psc_cols],1,sd))(sdv)*100
p3C <- ggplot(data.frame(g=G,pct=pct), aes(reorder(g,pct),pct)) + geom_col(fill="#7F8C8D", width=.6) +
  geom_hline(yintercept=50, linetype=2, colour="grey50") +
  labs(title="Expression variability", x=NULL, y="SD percentile (%)") +
  theme(axis.text.x=element_text(angle=30, hjust=1, size=6))
aucs <- data.frame(cohort=c("Discovery\n(6 vs 6)","GSE26566","GSE32225"),
                   auc=c(0.667, as.numeric(r4$auc), as.numeric(r25$auc)),
                   lo=c(0.354,0.718,0.666), hi=c(0.938,0.855,0.933))
p3D <- ggplot(aucs, aes(cohort, auc)) + geom_col(fill="#C0392B", width=.6) +
  geom_errorbar(aes(ymin=lo, ymax=hi), width=.15, linewidth=.4) +
  geom_hline(yintercept=.5, linetype=2, colour="grey50") +
  labs(title="AUC (discovery in-sample)", x=NULL, y="AUC (95% CI)") + ylim(0,1) +
  theme(axis.text.x=element_text(size=6))
fig3 <- ((p3A | p3B) / (p3C | p3D)) + plot_annotation(tag_levels="A")
ggsave(file.path(FD,"Fig3_panel_failure.pdf"), fig3, width=6.4, height=5.2)
ggsave(file.path(FD,"Fig3_panel_failure.png"), fig3, width=6.4, height=5.2, dpi=300)
cat("Fig1/Fig3 saved\n")
