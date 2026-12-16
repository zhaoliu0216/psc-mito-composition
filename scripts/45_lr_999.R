# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Route 2 final: 999-permutation ligand-receptor analysis + per-cell-type signalling totals
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
set.seed(20261210)
RD <- RESULTS

LR <- rbind(
  c("TGFB1","TGFBR1"), c("TGFB1","TGFBR2"), c("TGFB2","TGFBR1"), c("TGFB3","TGFBR2"),
  c("PDGFB","PDGFRB"), c("PDGFA","PDGFRA"), c("SPP1","CD44"), c("SPP1","ITGAV"),
  c("THBS1","CD47"), c("THBS1","SDC1"), c("JAG1","NOTCH2"), c("JAG1","NOTCH1"),
  c("IL6","IL6R"), c("CXCL12","CXCR4"), c("CCL2","CCR2"), c("CSF1","CSF1R"),
  c("LAMA2","ITGB1"), c("LAMB1","ITGB1"), c("VEGFA","KDR"), c("DLL4","NOTCH1"),
  c("MDK","SDC4"), c("SERPINE1","LRP1"), c("IGF1","IGF1R"), c("HGF","MET"),
  c("EGF","EGFR"), c("FGF2","FGFR1"), c("WNT2","FZD1"), c("WNT5A","ROR2"),
  c("CCN2","LRP6"), c("IL1B","IL1R1"), c("TNF","TNFRSF1A"), c("OSM","OSMR"))
colnames(LR) <- c("ligand","receptor")

obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct) >= 50]
obj <- subset(obj, cells = colnames(obj)[ct %in% keep]); ct <- obj$celltype
X <- GetAssayData(obj, assay = "RNA", layer = "data")
genes <- intersect(unique(c(LR[,1], LR[,2])), rownames(X))
Xl <- as.matrix(X[genes, , drop = FALSE])
types <- sort(unique(ct))
lr_ok <- LR[LR[,1] %in% genes & LR[,2] %in% genes, , drop = FALSE]
pair_names <- paste(lr_ok[,1], lr_ok[,2], sep = "->")

group_means <- function(labels) {
  D <- sapply(types, function(k) as.numeric(labels == k))
  M <- Xl %*% D / rep(colSums(D), each = nrow(Xl)); colnames(M) <- types; M
}
pair_score <- function(M) {
  lapply(seq_len(nrow(lr_ok)), function(i) outer(M[lr_ok[i,1], ], M[lr_ok[i,2], ]))
}

M0 <- group_means(ct); obs <- pair_score(M0); names(obs) <- pair_names

NP <- 999
per <- vector("list", NP)
for (p in seq_len(NP)) { per[[p]] <- setNames(pair_score(group_means(sample(ct))), pair_names) }
cat("permutations done:", NP, "\n")

rows <- list()
for (nm in pair_names) for (s in types) for (r in types) {
  if (s == r) next
  val <- obs[[nm]][s, r]
  nul <- vapply(per, function(L) L[[nm]][s, r], numeric(1))
  rows[[length(rows)+1]] <- data.frame(pair = nm, sender = s, receiver = r, score = val,
                                       p = (sum(nul >= val) + 1) / (NP + 1))
}
res <- do.call(rbind, rows); res$padj <- p.adjust(res$p, "BH")
res <- res[order(-res$score), ]
write.csv(res, file.path(RD, "U13_lr_interactions_999.csv"), row.names = FALSE)

# per-cell-type outgoing (sum over pairs and receivers) and incoming
outg <- aggregate(score ~ sender, data = res, FUN = sum)
inco <- aggregate(score ~ receiver, data = res, FUN = sum)
colnames(outg)[2] <- "outgoing"; colnames(inco)[2] <- "incoming"
tot <- merge(outg, inco, by.x = "sender", by.y = "receiver", all = TRUE)
colnames(tot)[1] <- "cell_type"
tot <- tot[order(-tot$outgoing), ]
write.csv(tot, file.path(RD, "U13_lr_totals.csv"), row.names = FALSE)

cat("\nSignalling strength by cell type:\n"); print(tot, row.names = FALSE)
cat("\nTop 15 significant interactions (padj<0.05):\n")
print(head(res[res$padj < 0.05, ][1:15, ], 15), row.names = FALSE)
