# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Route 2: ligand-receptor co-expression in the PSC atlas (CellPhoneDB-style, permutation tested)
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
set.seed(20261210)
RD <- RESULTS
OP <- OPRG_FILE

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
ct <- obj$celltype
keep <- names(table(ct))[table(ct) >= 50]
obj <- subset(obj, cells = colnames(obj)[ct %in% keep])
ct <- obj$celltype
X <- GetAssayData(obj, assay = "RNA", layer = "data")
genes <- unique(c(LR[,1], LR[,2]))
genes <- intersect(genes, rownames(X))
cat("cells:", ncol(X), " LR genes found:", length(genes), "/", length(unique(c(LR))), "\n")

Xl <- as.matrix(X[genes, , drop = FALSE])
types <- sort(unique(ct))
D <- sapply(types, function(k) as.numeric(ct == k))          # cells x types
means <- Xl %*% D / rep(colSums(D), each = nrow(Xl))          # genes x types
colnames(means) <- types

lr_ok <- LR[LR[,1] %in% genes & LR[,2] %in% genes, , drop = FALSE]
cat("usable pairs:", nrow(lr_ok), "\n")

score_mat <- function(M) {
  s <- matrix(NA, nrow(lr_ok), length(types), dimnames = list(paste(lr_ok[,1], lr_ok[,2], sep = "->"), types))
  for (i in seq_len(nrow(lr_ok))) {
    lig <- M[lr_ok[i,1], ]; rec <- M[lr_ok[i,2], ]
    s[i, ] <- lig * rec   # receiver score per type is symmetric here; sender-receiver below
  }
  s
}

# sender x receiver product, averaged over the 9x9 grid, kept per pair
pair_score <- function(M) {
  out <- list()
  for (i in seq_len(nrow(lr_ok))) {
    lig <- M[lr_ok[i,1], ]; rec <- M[lr_ok[i,2], ]
    out[[i]] <- outer(lig, rec)          # sender x receiver
  }
  names(out) <- paste(lr_ok[,1], lr_ok[,2], sep = "->")
  out
}

obs <- pair_score(means)
NP <- 199
null_max <- lapply(obs, function(z) numeric(0))
perm_store <- vector("list", NP)
for (p in seq_len(NP)) {
  perm_ct <- sample(ct)
  Dp <- sapply(types, function(k) as.numeric(perm_ct == k))
  Mp <- Xl %*% Dp / rep(colSums(Dp), each = nrow(Xl))
  colnames(Mp) <- types
  perm_store[[p]] <- pair_score(Mp)
}

rows <- list()
for (nm in names(obs)) {
  o <- obs[[nm]]
  for (s in types) for (r in types) {
    if (s == r) next
    val <- o[s, r]
    null <- vapply(perm_store, function(L) L[[nm]][s, r], numeric(1))
    pval <- (sum(null >= val) + 1) / (NP + 1)
    rows[[length(rows) + 1]] <- data.frame(pair = nm, sender = s, receiver = r,
                                           score = val, p = pval)
  }
}
res <- do.call(rbind, rows)
res <- res[order(-res$score), ]
res$padj <- p.adjust(res$p, "BH")
write.csv(res, file.path(RD, "U13_lr_interactions.csv"), row.names = FALSE)

cat("\nTop 20 ligand-receptor interactions:\n")
print(head(res, 20), row.names = FALSE)
cat("\nInteractions from cholangiocyte or HSC (padj<0.05), top 15:\n")
sub <- res[res$sender %in% c("Cholangiocyte","HSC") & res$padj < 0.05, ]
print(head(sub, 15), row.names = FALSE)
cat("\nsaved U13_lr_interactions.csv, rows:", nrow(res), "\n")
