# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# Route 3: spatial statistics for OXPHOS organisation (Moran's I + distance-to-niche profiles)
suppressPackageStartupMessages({library(Matrix)})
set.seed(20261210)
RD  <- RESULTS
VIS <- VISIUM_DIR
OP  <- OPRG_FILE
oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
SECT <- c(GSM7845914="PSC", GSM7845915="PSC", GSM7845916="PSC", GSM7845917="PSC",
          GSM7697868="Normal", GSM7697869="Normal", GSM7697870="Normal", GSM7697871="Normal")

G <- list(
  HSC   = c("ACTA2","COL1A1","COL1A2","PDGFRB","THY1","TAGLN","COL3A1"),
  CHO   = c("KRT19","KRT7","EPCAM","SOX9","HNF1B","CFTR"),
  HEP   = c("ALB","APOA1","TTR","HP","SERPINA1","CYP3A4"),
  IMM   = c("PTPRC","CD68","CD3E","LYZ","AIF1")
)
zs <- function(m) { s <- apply(m, 1, sd); s[s == 0 | is.na(s)] <- NA; (m - rowMeans(m)) / s }

load_section <- function(g) {
  d <- file.path(VIS, g)
  m <- readMM(gzfile(file.path(d, "matrix.mtx.gz")))
  f <- read.delim(gzfile(file.path(d, "features.tsv.gz")), header = FALSE)
  b <- readLines(gzfile(file.path(d, "barcodes.tsv.gz")))
  pos <- read.delim(gzfile(file.path(d, "tissue_positions_list.csv.gz")), header = FALSE, sep = ",")
  colnames(pos) <- c("barcode","in_tissue","array_row","array_col","pxl_row","pxl_col")
  rownames(m) <- make.unique(f[[2]]); colnames(m) <- b
  keep <- pos$barcode[pos$in_tissue == 1]
  keep <- intersect(keep, colnames(m))
  m <- m[, keep, drop = FALSE]
  pos <- pos[match(keep, pos$barcode), ]
  lib <- colSums(m); m <- m[, lib > 0, drop = FALSE]; pos <- pos[lib > 0, ]
  list(counts = m, pos = pos)
}

moran_biv <- function(x, y, W, nperm = 199) {
  x <- as.numeric(scale(x)); y <- as.numeric(scale(y))
  S0 <- sum(W)
  I <- (length(x) / S0) * as.numeric(crossprod(x, W %*% y)) / as.numeric(crossprod(x, x))
  null <- replicate(nperm, {
    yy <- sample(y)
    (length(x) / S0) * as.numeric(crossprod(x, W %*% yy)) / as.numeric(crossprod(x, x))
  })
  p <- (sum(abs(null) >= abs(I)) + 1) / (nperm + 1)
  c(I = I, P = p)
}

knn_W <- function(pos, k = 6) {
  xy <- cbind(pos$array_col, pos$array_row)
  n <- nrow(xy)
  d <- as.matrix(dist(xy))
  W <- matrix(0, n, n)
  for (i in seq_len(n)) {
    nb <- order(d[i, ])[2:(k + 1)]
    W[i, nb] <- 1
  }
  W / rowSums(W)
}

res <- list()
for (g in names(SECT)) {
  s <- tryCatch(load_section(g), error = function(e) NULL)
  if (is.null(s)) { cat("skip", g, "\n"); next }
  cnt <- s$counts
  sc  <- colSums(cnt)
  lc  <- log2(t(t(cnt) / sc) * 1e6 + 1)
  kk  <- intersect(oprg, rownames(lc))
  score <- colMeans(zs(lc[kk, , drop = FALSE]), na.rm = TRUE)
  gs <- sapply(names(G), function(nm) {
    gg <- intersect(G[[nm]], rownames(lc))
    if (length(gg) < 2) return(rep(NA, ncol(lc)))
    colMeans(zs(lc[gg, , drop = FALSE]), na.rm = TRUE)
  })
  W <- knn_W(s$pos, 6)
  m_hsc <- moran_biv(score, gs[, "HSC"], W)
  m_cho <- moran_biv(score, gs[, "CHO"], W)
  m_hep <- moran_biv(score, gs[, "HEP"], W)
  # distance to fibroductular niche (top quartile of both HSC and CHO)
  qh <- quantile(gs[, "HSC"], .75, na.rm = TRUE); qc <- quantile(gs[, "CHO"], .75, na.rm = TRUE)
  niche <- which(gs[, "HSC"] >= qh & gs[, "CHO"] >= qc)
  dprof <- NA; trend <- NA
  if (length(niche) >= 5) {
    xy <- cbind(s$pos$array_col, s$pos$array_row) * 100  # microns
    dm <- as.matrix(dist(xy))
    dmin <- apply(dm[, niche, drop = FALSE], 1, min)
    dprof <- dmin
    trend <- cor(score, dmin, method = "spearman")
  }
  res[[g]] <- data.frame(section = g, group = SECT[[g]], spots = ncol(lc),
                         I_HSC = m_hsc["I"], P_HSC = m_hsc["P"],
                         I_CHO = m_cho["I"], P_CHO = m_cho["P"],
                         I_HEP = m_hep["I"], P_HEP = m_hep["P"],
                         dist_trend = trend,
                         score_sd = sd(score))
  cat(sprintf("%s %-6s spots=%4d  I(HSC)=%6.3f P=%.3f  I(CHO)=%6.3f P=%.3f  dist rho=%.2f\n",
              g, SECT[[g]], ncol(lc), m_hsc["I"], m_hsc["P"], m_cho["I"], m_cho["P"], trend))
}
out <- do.call(rbind, res)
write.csv(out, file.path(RD, "U12_spatial_moran.csv"), row.names = FALSE)
cat("\nsaved U12_spatial_moran.csv\n")
print(round(out[, c("I_HSC","P_HSC","I_CHO","P_CHO","I_HEP","dist_trend")], 3))
