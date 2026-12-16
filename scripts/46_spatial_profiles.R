# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Spatial distance profiles to the fibroductular niche (for Fig 4)
suppressPackageStartupMessages({library(Matrix)})
set.seed(20261210)
RD  <- RESULTS
VIS <- VISIUM_DIR
OP  <- OPRG_FILE
oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
SECT <- c(GSM7845914="PSC", GSM7845915="PSC", GSM7845916="PSC", GSM7845917="PSC",
          GSM7697868="Normal", GSM7697869="Normal", GSM7697870="Normal", GSM7697871="Normal")
G <- list(HSC = c("ACTA2","COL1A1","COL1A2","PDGFRB","THY1","TAGLN","COL3A1"),
          CHO = c("KRT19","KRT7","EPCAM","SOX9","HNF1B","CFTR"),
          HEP = c("ALB","APOA1","TTR","HP","SERPINA1","CYP3A4"))
zs <- function(m) { s <- apply(m, 1, sd); s[s == 0 | is.na(s)] <- NA; (m - rowMeans(m)) / s }

load_section <- function(g) {
  d <- file.path(VIS, g)
  m <- readMM(gzfile(file.path(d, "matrix.mtx.gz")))
  f <- read.delim(gzfile(file.path(d, "features.tsv.gz")), header = FALSE)
  b <- readLines(gzfile(file.path(d, "barcodes.tsv.gz")))
  pos <- read.delim(gzfile(file.path(d, "tissue_positions_list.csv.gz")), header = FALSE, sep = ",")
  colnames(pos) <- c("barcode","in_tissue","array_row","array_col","pxl_row","pxl_col")
  rownames(m) <- make.unique(f[[2]]); colnames(m) <- b
  keep <- intersect(pos$barcode[pos$in_tissue == 1], colnames(m))
  m <- m[, keep, drop = FALSE]; pos <- pos[match(keep, pos$barcode), ]
  lib <- colSums(m); ok <- lib > 0
  list(counts = m[, ok], pos = pos[ok, ])
}

BINS <- c(0, 50, 100, 150, 200, 300, 1000)
prof <- list(); maps <- list()
for (g in names(SECT)) {
  s <- load_section(g); cnt <- s$counts
  lc <- log2(t(t(cnt) / colSums(cnt)) * 1e6 + 1)
  score <- colMeans(zs(lc[intersect(oprg, rownames(lc)), , drop = FALSE]), na.rm = TRUE)
  hsc <- colMeans(zs(lc[intersect(G$HSC, rownames(lc)), , drop = FALSE]), na.rm = TRUE)
  cho <- colMeans(zs(lc[intersect(G$CHO, rownames(lc)), , drop = FALSE]), na.rm = TRUE)
  hep <- colMeans(zs(lc[intersect(G$HEP, rownames(lc)), , drop = FALSE]), na.rm = TRUE)
  qh <- quantile(hsc, .75); qc <- quantile(cho, .75)
  niche <- which(hsc >= qh & cho >= qc)
  xy <- cbind(s$pos$array_col, s$pos$array_row) * 100
  dm <- as.matrix(dist(xy))
  dmin <- apply(dm[, niche, drop = FALSE], 1, min)
  b <- cut(dmin, BINS, right = FALSE, labels = FALSE)
  mn <- tapply(score, b, mean); se <- tapply(score, b, function(v) sd(v) / sqrt(length(v)))
  nn <- tapply(score, b, length)
  df <- data.frame(section = g, group = SECT[[g]],
                   bin = as.integer(names(mn)),
                   dist_mid = (BINS[-1] + BINS[-length(BINS)])[as.integer(names(mn))] / 2,
                   mean = as.numeric(mn), se = as.numeric(se), n = as.numeric(nn))
  prof[[g]] <- df
  if (g %in% c("GSM7845917", "GSM7697871")) {
    maps[[g]] <- data.frame(section = g, group = SECT[[g]], col = s$pos$array_col, row = s$pos$array_row,
                            score = score, hsc = hsc, cho = cho, hep = hep, dist = dmin)
  }
  cat(g, SECT[[g]], "niche spots:", length(niche), "\n")
}
P <- do.call(rbind, prof); write.csv(P, file.path(RD, "U12_distance_profiles.csv"), row.names = FALSE)
M <- do.call(rbind, maps); write.csv(M, file.path(RD, "U12_maps.csv"), row.names = FALSE)
cat("saved profiles and maps\n")
