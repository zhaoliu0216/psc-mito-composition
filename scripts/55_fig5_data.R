# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Fig 5 expansion: 9x9 sender-receiver matrix, per-donor consistency, spatial SPP1/CD44
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
set.seed(20261210)
RD  <- RESULTS
VIS <- VISIUM_DIR

obj <- readRDS(file.path(RD, "psc_scrna_atlas_qc2.rds")); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct) >= 50]
obj <- subset(obj, cells = colnames(obj)[ct %in% keep]); ct <- obj$celltype
donor <- obj$orig.ident
X <- GetAssayData(obj, assay = "RNA", layer = "data")

LR <- rbind(c("TGFB1","TGFBR2"), c("SPP1","CD44"), c("SPP1","ITGAV"), c("THBS1","CD47"),
            c("THBS1","SDC1"), c("LAMB1","ITGB1"), c("LAMA2","ITGB1"), c("CXCL12","CXCR4"),
            c("PDGFB","PDGFRB"), c("JAG1","NOTCH2"))
colnames(LR) <- c("ligand","receptor")
genes <- intersect(unique(c(LR[,1], LR[,2])), rownames(X))
types <- sort(unique(ct))
gm <- function(labels, cols) {
  M <- as.matrix(X[genes, cols, drop = FALSE])
  D <- sapply(types, function(k) as.numeric(labels == k))
  out <- M %*% D / rep(colSums(D), each = length(genes))
  colnames(out) <- types
  rownames(out) <- genes
  out
}

## 9x9 total interaction strength (sum over the 10 pairs)
M0 <- gm(ct, seq_along(ct))
tot <- matrix(0, length(types), length(types), dimnames = list(types, types))
for (i in seq_len(nrow(LR))) {
  tot <- tot + outer(M0[LR[i,1], ], M0[LR[i,2], ])
}
write.csv(data.frame(sender = rownames(tot), as.data.frame(tot), check.names = FALSE),
          file.path(RD, "U19_lr_matrix.csv"), row.names = FALSE)

## per-donor score for the six strongest pairs
top_pairs <- c("CXCL12->CXCR4","SPP1->CD44","LAMB1->ITGB1","THBS1->CD47","LAMA2->ITGB1","SPP1->ITGAV")
pair_of <- function(nm) { i <- which(paste(LR[,1], LR[,2], sep = "->") == nm); if (length(i)) LR[i, ] else NULL }
sender_of <- c("CXCL12->CXCR4"="HSC","SPP1->CD44"="Cholangiocyte","LAMB1->ITGB1"="HSC",
               "THBS1->CD47"="HSC","LAMA2->ITGB1"="HSC","SPP1->ITGAV"="Cholangiocyte")
receiver_of <- c("CXCL12->CXCR4"="T_cell","SPP1->CD44"="Macrophage","LAMB1->ITGB1"="Cholangiocyte",
                 "THBS1->CD47"="Cholangiocyte","LAMA2->ITGB1"="Cholangiocyte","SPP1->ITGAV"="HSC")
rows <- list()
for (d in unique(donor)) {
  idx <- which(donor == d)
  Md <- gm(ct[idx], idx)
  for (nm in top_pairs) {
    pr <- pair_of(nm); if (is.null(pr)) next
    rows[[length(rows)+1]] <- data.frame(donor = d, pair = nm,
      score = Md[pr[1], sender_of[nm]] * Md[pr[2], receiver_of[nm]])
  }
}
PD <- do.call(rbind, rows)
write.csv(PD, file.path(RD, "U19_lr_per_donor.csv"), row.names = FALSE)
cat("per-donor rows:", nrow(PD), " donors:", length(unique(PD$donor)), "\n")
print(round(tapply(PD$score, list(PD$pair, PD$donor), mean), 3))

## spatial SPP1 / CD44 in one PSC section
load_section <- function(g) {
  d <- file.path(VIS, g)
  m <- readMM(gzfile(file.path(d, "matrix.mtx.gz")))
  f <- read.delim(gzfile(file.path(d, "features.tsv.gz")), header = FALSE)
  b <- readLines(gzfile(file.path(d, "barcodes.tsv.gz")))
  pos <- read.delim(gzfile(file.path(d, "tissue_positions_list.csv.gz")), header = FALSE, sep = ",")
  colnames(pos) <- c("barcode","in_tissue","array_row","array_col","pxl_row","pxl_col")
  rownames(m) <- make.unique(f[[2]]); colnames(m) <- b
  keep <- intersect(pos$barcode[pos$in_tissue == 1], colnames(m))
  list(counts = m[, keep, drop = FALSE], pos = pos[match(keep, pos$barcode), ])
}
s <- load_section("GSM7845917")
lc <- log2(t(t(s$counts) / colSums(s$counts)) * 1e6 + 1)
sp <- data.frame(col = s$pos$array_col, row = s$pos$array_row,
                 SPP1 = as.numeric(lc["SPP1", ]), CD44 = as.numeric(lc["CD44", ]),
                 CD47 = as.numeric(lc["CD47", ]), CXCR4 = as.numeric(lc["CXCR4", ]))
write.csv(sp, file.path(RD, "U19_lr_spatial.csv"), row.names = FALSE)
cat("spatial spots:", nrow(sp), " SPP1 detected in", sum(sp$SPP1 > 0), "\n")
