# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Build Fig 1 (measurement problem) and Fig 3 (4-gene panel failure)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(pROC); library(scales)
})
set.seed(20261210)
theme_set(theme_classic(base_size = 9) +
          theme(plot.title = element_text(size = 9, face = "bold"),
                axis.title = element_text(size = 8),
                legend.position = "none"))

E  <- RAW_INPUT
OP <- OPRG_FILE
T4 <- T4_FILE
RD <- RESULTS
FD <- FIGS
G  <- c("COX5A","PSAP","THBS1","COX8A")
COL <- c(PSC="#C0392B", Healthy="#2E86C1", Other="#95A5A6")

## ---------- data ----------
x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
ii <- which(m>100); m[ii] <- log2(m[ii]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])

lines <- readLines(file.path(E,"GSE159676_series_matrix.txt"), warn=FALSE)
cond <- gsub('"','',strsplit(lines[startsWith(lines,"!Sample_characteristics_ch1")][1],"\t")[[1]][-1])
cond <- gsub("condition: ","",cond)
tab_i <- grep("^!series_matrix_table_begin", lines)[1]+1
gsm <- gsub('"','',strsplit(lines[tab_i],"\t")[[1]][-1])
grp <- setNames(cond, gsm)

oprg_all <- unique(trimws(read.csv(OP, stringsAsFactors=FALSE)[[1]]))
oprg <- intersect(oprg_all, rownames(rs))
s4 <- colMeans(t(scale(t(rs[G,]))))
sP <- colMeans(t(scale(t(rs[oprg,]))), na.rm=TRUE)
t4 <- read.csv(T4, row.names=1); t4 <- t4[intersect(rownames(t4), colnames(rs)), ]
sc <- s4[rownames(t4)]; sp <- sP[rownames(t4)]; gg <- grp[rownames(t4)]
cond_short <- c("Primary sclerosing cholangitis"="PSC","Liver tissue healthy"="Healthy",
                "Non alcoholic steatohepatitis"="NASH","Primary biliary cirrhosis"="PBC",
                "Autoimmune hepatitis"="AIH","Haemochromatosis"="HH","Alcohol related"="ALD")
gg2 <- cond_short[gg]; gg2[is.na(gg2)] <- "Other"
df <- data.frame(hep=t4$Hepatocyte, macro=t4$Macrophage, hsc=t4$HSC_Fibroblast,
                 s4=sc, sp=sp, grp=factor(gg2, levels=c("Healthy","PSC","NASH","PBC","AIH","HH","ALD","Other")))
rho1 <- cor(df$hep, df$sp, method="spearman"); rho2 <- cor(df$hep, df$s4, method="spearman")

## mediation (donor level: 6 PSC donors with biopsies averaged vs 6 controls)
psc_rows <- which(df$grp == "PSC"); ctrl_rows <- which(df$grp == "Healthy")
spd  <- sapply(1:6, function(i) mean(df$sp[psc_rows[c(i, i + 6)]]))
hepd <- sapply(1:6, function(i) mean(df$hep[psc_rows[c(i, i + 6)]]))
dm <- data.frame(sp = c(spd, df$sp[ctrl_rows]), hep = c(hepd, df$hep[ctrl_rows]),
                 grp = c(rep("PSC", 6), rep("Healthy", 6)))
d1 <- data.frame(y = dm$sp, x = as.integer(dm$grp == "PSC"), M = as.numeric(scale(dm$hep)))
c_tot <- coef(lm(y ~ x, d1))[2]; a <- coef(lm(M ~ x, d1))[2]
b <- coef(lm(y ~ x + M, d1))[3]; c_dir <- coef(lm(y ~ x + M, d1))[2]
prop <- (c_tot - c_dir) / c_tot

## external AUCs
ex <- read.csv(file.path(RD,"GSE26566_expr.csv"), check.names=FALSE, row.names=1)
mm <- log2(pmax(as.matrix(ex),1))
meta <- read.csv(file.path(RD,"GSE26566_meta.csv"), row.names=1)
grpex <- setNames(as.character(meta$group), rownames(meta))[colnames(mm)]
kk <- grpex %in% c("CCA","Surrounding"); mm <- mm[,kk]; grpex <- grpex[kk]
ye <- as.integer(grpex=="CCA")
auc4 <- as.numeric(roc(ye, colMeans(t(scale(t(mm[G,])))), quiet=TRUE, direction="<")$auc)
aucP <- as.numeric(roc(ye, colMeans(t(scale(t(mm[intersect(oprg_all,rownames(mm)),]))), na.rm=TRUE), quiet=TRUE, direction="<")$auc)

## ---------- Fig 1 ----------
pA <- ggplot(df, aes(hep, sp)) +
  geom_point(aes(colour=grp), size=1.6, alpha=.85) +
  geom_smooth(method="lm", se=TRUE, colour="black", linewidth=.6) +
  scale_colour_manual(values=c(Healthy=COL["Healthy"],PSC=COL["PSC"],NASH="#8E44AD",PBC="#16A085",
                               AIH="#D35400",HH="#7F8C8D",ALD="#34495E",Other="#BDC3C7")) +
  labs(title=sprintf("Bulk OXPHOS vs hepatocyte content (rho = %.2f)", rho1),
       x="Hepatocyte fraction", y="OXPHOS pathway score (z)") +
  theme(legend.position=c(.02,.98), legend.justification=c(0,1),
        legend.title=element_blank(), legend.key.size=unit(.3,"cm"), legend.text=element_text(size=6))

pB <- ggplot(df, aes(hep, s4)) +
  geom_point(aes(colour=grp), size=1.6, alpha=.85) +
  geom_smooth(method="lm", se=TRUE, colour="black", linewidth=.6) +
  scale_colour_manual(values=c(Healthy=COL["Healthy"],PSC=COL["PSC"],NASH="#8E44AD",PBC="#16A085",
                               AIH="#D35400",HH="#7F8C8D",ALD="#34495E",Other="#BDC3C7")) +
  labs(title=sprintf("4-gene score vs hepatocyte content (rho = %.2f)", rho2),
       x="Hepatocyte fraction", y="4-gene score (z)")

pC <- ggplot(df, aes(reorder(grp, sp, FUN=median), sp, fill=grp)) +
  geom_boxplot(outlier.size=.5, linewidth=.3) +
  geom_jitter(width=.15, size=.7, alpha=.6) +
  scale_fill_manual(values=c(Healthy=COL["Healthy"],PSC=COL["PSC"],NASH="#8E44AD",PBC="#16A085",
                             AIH="#D35400",HH="#7F8C8D",ALD="#34495E",Other="#BDC3C7")) +
  labs(title="OXPHOS score by diagnosis", x=NULL, y="OXPHOS pathway score (z)") +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=7))

pD <- ggplot(data.frame(k="Hepatocyte-mediated\nshare of the PSC effect", v=prop), aes(k,v)) +
  geom_col(fill="#2E86C1", width=.45) +
  geom_text(aes(label=sprintf("%.0f%%", 100*v)), vjust=-.4, size=3) +
  labs(title=sprintf("Total %.2f to direct %.2f", c_tot, c_dir),
       x=NULL, y="Mediated proportion") +
  ylim(0, 1) +
  theme(axis.text.x=element_text(size=7))

pE <- ggplot(data.frame(k=c("4-gene\nscore","OXPHOS\npathway"), v=c(auc4,aucP),
                        d=c("higher in CCA","lower in CCA")),
             aes(k, v, fill=k)) +
  geom_col(width=.6) + geom_hline(yintercept=.5, linetype=2, colour="grey50") +
  geom_text(aes(label=sprintf("%.3f\n%s", v, d)), vjust=-.25, size=2.4) +
  scale_fill_manual(values=c("#C0392B","#2E86C1")) +
  labs(title="Same cohort, opposite directions (GSE26566)", x=NULL, y="AUC (CCA vs surrounding)") +
  ylim(0,1) + theme(axis.text.x=element_text(size=7))

fig1 <- (pA | pB) / (pC | pD | pE) + plot_layout(heights=c(1,1))
ggsave(file.path(FD,"Fig1_measurement.pdf"), fig1, width=7.2, height=5.4)
ggsave(file.path(FD,"Fig1_measurement.png"), fig1, width=7.2, height=5.4, dpi=300)

## ---------- Fig 3 ----------
psc_cols <- colnames(rs)[14:25]
z12 <- t(scale(t(rs[G, psc_cols]))); s12 <- colMeans(z12)
ab <- data.frame(a=s12[1:6], b=s12[7:12])
rab <- cor(ab$a, ab$b)
pA3 <- ggplot(ab, aes(a,b)) + geom_point(size=1.8, colour="#C0392B") +
  geom_smooth(method="lm", se=FALSE, colour="black", linewidth=.5) +
  geom_abline(slope=1, intercept=0, linetype=2, colour="grey50") +
  coord_equal(xlim=c(-2,2), ylim=c(-2,2)) +
  labs(title=sprintf("Same donor, two arrays: r = %.2f", rab),
       x="4-gene score, array a", y="4-gene score, array b")

icc <- data.frame(gene=c(G,"4-gene score"),
                  r=c(sapply(G, function(g) cor(rs[g,psc_cols][1:6], rs[g,psc_cols][7:12])), rab))
pB3 <- ggplot(icc, aes(reorder(gene, r), r)) + geom_col(fill="#E67E22", width=.6) +
  geom_hline(yintercept=0, colour="grey40") +
  labs(title="Array-to-array correlation (same donor)", x=NULL, y="Pearson r (array a vs b)") +
  theme(axis.text.x=element_text(angle=30, hjust=1, size=7))

sdv <- apply(rs[G, psc_cols], 1, sd); pct <- ecdf(apply(rs[, psc_cols],1,sd))(sdv)*100
pC3 <- ggplot(data.frame(g=G, pct=pct), aes(reorder(g,pct), pct)) +
  geom_col(fill="#7F8C8D", width=.6) + geom_hline(yintercept=50, linetype=2, colour="grey50") +
  labs(title="Expression variability within PSC livers", x=NULL,
       y="SD percentile among all genes (%)") +
  theme(axis.text.x=element_text(angle=30, hjust=1, size=7))

aucs <- data.frame(cohort=c("Discovery\n(6 vs 6)","GSE26566\n(104 vs 59)","GSE32225\n(149 vs 6)"),
                   auc=c(0.667,0.787,0.800), lo=c(0.354,0.718,0.666), hi=c(0.938,0.855,0.933))
pD3 <- ggplot(aucs, aes(cohort, auc)) +
  geom_col(fill="#C0392B", width=.6) +
  geom_errorbar(aes(ymin=lo, ymax=hi), width=.15, linewidth=.4) +
  geom_hline(yintercept=.5, linetype=2, colour="grey50") +
  labs(title="AUC of the 4-gene score", x=NULL, y="AUC (95% CI)") + ylim(0,1) +
  theme(axis.text.x=element_text(size=7))

fig3 <- (pA3 | pB3) / (pC3 | pD3)
ggsave(file.path(FD,"Fig3_panel_failure.pdf"), fig3, width=6.4, height=5.2)
ggsave(file.path(FD,"Fig3_panel_failure.png"), fig3, width=6.4, height=5.2, dpi=300)

cat("Fig1/Fig3 saved. rho_pathway=", round(rho1,3), " rho_4gene=", round(rho2,3),
    " mediation=", round(prop,3), " r_ab=", round(rab,3), "\n")
cat("AUC 4gene CCA:", round(auc4,3), " pathway CCA:", round(aucP,3), "\n")
