# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# U3: composition analysis — the 4-gene panel tracks macrophage/HSC content,
#     while the bulk OXPHOS pathway score tracks hepatocyte content.
suppressPackageStartupMessages({library(pROC)})

E  <- RAW_INPUT
OP <- OPRG_FILE
T4 <- T4_FILE
RD <- RESULTS
FD <- FIGS
G  <- c("COX5A","PSAP","THBS1","COX8A")

## expression
x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors=FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
ii <- which(m>100); m[ii] <- log2(m[ii]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])

## conditions from series matrix
lines <- readLines(file.path(E,"GSE159676_series_matrix.txt"), warn=FALSE)
cond <- gsub('"','',strsplit(lines[startsWith(lines,"!Sample_characteristics_ch1")][1],"\t")[[1]][-1])
cond <- gsub("condition: ","",cond)
tab_i <- grep("^!series_matrix_table_begin", lines)[1]+1
gsm <- gsub('"','',strsplit(lines[tab_i],"\t")[[1]][-1])
grp <- setNames(cond, gsm)

## scores (z within all 33 samples)
o <- read.csv(OP, stringsAsFactors=FALSE); oprg <- unique(trimws(o[[1]]))
oprg <- oprg[oprg %in% rownames(rs)]
z4 <- t(scale(t(rs[G,]))); s4 <- colMeans(z4)
zo <- t(scale(t(rs[oprg,]))); so <- colMeans(zo, na.rm=TRUE)

t4 <- read.csv(T4, row.names=1)
t4 <- t4[colnames(rs)[colnames(rs) %in% rownames(t4)], ]
sc  <- s4[rownames(t4)]; sp <- so[rownames(t4)]
g   <- grp[rownames(t4)]

ct <- c("Macrophage","HSC_Fibroblast","Hepatocyte","Cholangiocyte","T_cell","Plasma_cell")
cor4 <- sapply(ct, function(k) cor(sc, t4[[k]], method="spearman"))
corP <- sapply(ct, function(k) cor(sp, t4[[k]], method="spearman"))
tab_cor <- data.frame(cell_type=ct, rho_4gene=round(cor4,3), rho_pathway=round(corP,3))
write.csv(tab_cor, file.path(RD,"U3_correlations.csv"), row.names=FALSE)

## group comparison PSC vs healthy only
sel <- g =="Primary sclerosing cholangitis" | g =="Liver tissue healthy"
y <- as.integer(g[sel]=="Primary sclerosing cholangitis")
a4 <- as.numeric(roc(y, sc[sel], quiet=TRUE, direction="<")$auc)
ap <- as.numeric(roc(y, sp[sel], quiet=TRUE, direction="<")$auc)

## mediation: group -> macrophage+HSC -> 4-gene score (n=12)
d <- data.frame(y=sc[sel], x=y, M=scale(t4$Macrophage[sel]+t4$HSC_Fibroblast[sel])[,1])
c_tot <- coef(lm(y~x, d))[2]
a <- coef(lm(M~x, d))[2]
b <- coef(lm(y~x+M, d))[3]
c_dir <- coef(lm(y~x+M, d))[2]
prop4 <- (c_tot - c_dir)/c_tot

## mediation: group -> hepatocyte -> pathway score
d2 <- data.frame(y=sp[sel], x=y, M=scale(t4$Hepatocyte[sel])[,1])
c2 <- coef(lm(y~x, d2))[2]; a2 <- coef(lm(M~x,d2))[2]
b2 <- coef(lm(y~x+M,d2))[3]; c2d <- coef(lm(y~x+M,d2))[2]
propP <- (c2-c2d)/c2

out <- data.frame(
  metric=c("AUC_4gene_6v6","AUC_pathway_6v6","total_effect_4gene","direct_4gene","mediated_prop_4gene",
           "total_effect_pathway","direct_pathway","mediated_prop_pathway"),
  value=round(c(a4, ap, c_tot, c_dir, prop4, c2, c2d, propP),3))
write.csv(out, file.path(RD,"U3_mediation.csv"), row.names=FALSE)

## figure
pdf(file.path(FD,"U3_composition.pdf"), width=7.4, height=6.2)
par(mfrow=c(2,2), mar=c(4,4,2.2,1), las=1)
plot(t4$Macrophage, sc, pch=19, col=ifelse(g=="Primary sclerosing cholangitis","#C0392B","#7F8C8D"),
     xlab="Macrophage fraction", ylab="4-gene score", main=sprintf("4-gene score vs macrophages (rho=%.2f)", cor4["Macrophage"]))
abline(lm(sc~t4$Macrophage), lwd=2, col="#C0392B")
plot(t4$HSC_Fibroblast, sc, pch=19, col=ifelse(g=="Primary sclerosing cholangitis","#C0392B","#7F8C8D"),
     xlab="HSC/fibroblast fraction", ylab="4-gene score", main=sprintf("4-gene score vs HSC (rho=%.2f)", cor4["HSC_Fibroblast"]))
abline(lm(sc~t4$HSC_Fibroblast), lwd=2, col="#C0392B")
plot(t4$Hepatocyte, sp, pch=19, col=ifelse(g=="Primary sclerosing cholangitis","#2E86C1","#7F8C8D"),
     xlab="Hepatocyte fraction", ylab="OXPHOS pathway score", main=sprintf("Pathway score vs hepatocytes (rho=%.2f)", corP["Hepatocyte"]))
abline(lm(sp~t4$Hepatocyte), lwd=2, col="#2E86C1")
barplot(c(prop4, propP), names.arg=c("4-gene\n(mediator: macro+HSC)","Pathway\n(mediator: hepatocyte)"),
        col=c("#C0392B","#2E86C1"), ylim=c(-0.2,1.2), ylab="Mediated proportion", main="Mediation of PSC-control difference")
abline(h=0, col="grey60")
dev.off()

cat("=== correlations ===\n"); print(tab_cor)
cat("=== mediation ===\n"); print(out)
