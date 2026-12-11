# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Donor-level re-analysis of GSE159676 (6 PSC donors x 2 arrays a/b)
# 1) average a/b within donor  2) recompute score/AUC/permutation at donor level
# 3) ICC of a/b technical replicates  4) sample-level vs donor-level comparison

suppressPackageStartupMessages({library(pROC)})
set.seed(20261210)

E   <- RAW_INPUT
RD  <- RESULTS
G   <- c("COX5A", "PSAP", "THBS1", "COX8A")

## ---- expression ----
x <- read.csv(file.path(E, "GSE159676-data.csv"), check.names = FALSE, stringsAsFactors = FALSE)
sym <- x[[1]]; m <- as.matrix(x[, -1]); storage.mode(m) <- "double"
idx <- which(m > 100); m[idx] <- log2(m[idx]); m[is.na(m)] <- 0
rs <- rowsum(m, group = sym, reorder = TRUE)
rs <- rs / as.vector(table(sym)[rownames(rs)])

## ---- metadata from series matrix (GSM order == characteristics order) ----
lines <- readLines(file.path(E, "GSE159676_series_matrix.txt"), warn = FALSE)
get_field <- function(key) {
  l <- lines[startsWith(lines, key)][1]
  v <- strsplit(l, "\t")[[1]][-1]
  gsub('"', "", v)
}
cond <- gsub("condition: ", "", get_field("!Sample_characteristics_ch1"))
ttl  <- get_field("!Sample_title")
tab_i <- grep("^!series_matrix_table_begin", lines)[1] + 1
gsm  <- gsub('"', "", strsplit(lines[tab_i], "\t")[[1]][-1])
meta <- data.frame(gsm = gsm, title = ttl, condition = cond, stringsAsFactors = FALSE)
meta <- meta[meta$gsm %in% colnames(rs), ]
meta$donor <- ifelse(grepl("_a$", meta$title), sub(".*PSC_([0-9]+)_a", "PSC\\1", meta$title),
              ifelse(grepl("_b$", meta$title), sub(".*PSC_([0-9]+)_b", "PSC\\1", meta$title), meta$title))
print(table(meta$condition))

## ---- donor-level matrix: average a/b ----
psc <- meta[meta$condition == "Primary sclerosing cholangitis", ]
stopifnot(nrow(psc) == 12, length(unique(psc$donor)) == 6)
avg <- sapply(split(psc$gsm, psc$donor), function(g) rowMeans(rs[, g, drop = FALSE]))
colnames(avg) <- paste0("D_", colnames(avg))
ctrl <- meta$gsm[meta$condition == "Liver tissue healthy"]
donor_mat <- cbind(avg, rs[, ctrl])

## ---- score at donor level ----
z <- t(scale(t(donor_mat[G, ])))
s <- colMeans(z)
y <- c(rep(1, ncol(avg)), rep(0, length(ctrl)))

auc_ci <- function(y, s) { r <- roc(y, s, quiet = TRUE, direction = "<"); c(as.numeric(r$auc), as.numeric(ci.auc(r))[c(1,3)]) }
a_s <- auc_ci(y, s)
p_w <- wilcox.test(s[y == 1], s[y == 0])$p.value
B <- 5000; null <- replicate(B, as.numeric(roc(sample(y), s, quiet = TRUE, direction = "<")$auc))
p_perm <- (sum(null >= a_s[1]) + 1) / (B + 1)

## ---- sample-level (old, anti-conservative) for comparison ----
sm <- rs[, meta$gsm[meta$condition %in% c("Primary sclerosing cholangitis","Liver tissue healthy")]]
ys <- as.integer(meta$condition[meta$condition %in% c("Primary sclerosing cholangitis","Liver tissue healthy")] == "Primary sclerosing cholangitis")
zs <- t(scale(t(sm[G, ]))); ss <- colMeans(zs)
a_old <- auc_ci(ys, ss)

## ---- ICC of a/b replicates (one-way random effects, k=2) ----
icc11 <- function(a, b) {
  d <- data.frame(v = c(a, b), g = rep(seq_along(a), 2))
  msb <- anova(lm(v ~ factor(g), data = d))[["Mean Sq"]][1]
  msw <- anova(lm(v ~ factor(g), data = d))[["Mean Sq"]][2]
  k <- 2
  (msb - msw) / (msb + (k - 1) * msw)
}
a_idx <- psc$gsm[grepl("_a$", psc$title)]; b_idx <- psc$gsm[grepl("_b$", psc$title)]
ord <- sub(".*PSC_([0-9]+)_.*", "\\1", psc$title)
a_idx <- psc$gsm[grepl("_a$", psc$title)][order(as.numeric(sub(".*PSC_([0-9]+)_.*", "\\1", psc$title[grepl("_a$", psc$title)])))]
b_idx <- psc$gsm[grepl("_b$", psc$title)][order(as.numeric(sub(".*PSC_([0-9]+)_.*", "\\1", psc$title[grepl("_b$", psc$title)])))]
z_all <- t(scale(t(rs[G, c(a_idx, b_idx)])))
sa <- colMeans(z_all[, 1:6]); sb <- colMeans(z_all[, 7:12])
icc_score <- icc11(sa, sb)
icc_gene <- sapply(G, function(g) icc11(rs[g, a_idx], rs[g, b_idx]))

## ---- LOOCV at donor level ----
df <- data.frame(y = y, t(z)); loo <- numeric(length(y))
for (i in seq_along(y)) {
  f <- glm(y ~ ., data = df[-i, ], family = binomial)
  loo[i] <- predict(f, newdata = df[i, , drop = FALSE], type = "response")
}
a_loo <- as.numeric(roc(y, loo, quiet = TRUE, direction = "<")$auc)

## ---- save ----
out <- data.frame(
  metric = c("n_PSC_donors","n_controls","AUC_donor","AUC_donor_lo","AUC_donor_hi","P_wilcoxon_donor",
             "P_permutation_donor","AUC_samplelevel_12v6","ICC_score_ab","LOOCV_AUC_donor"),
  value = round(c(ncol(avg), length(ctrl), a_s, p_w, p_perm, a_old[1], icc_score, a_loo), 4))
write.csv(out, file.path(RD, "U1_donor_level.csv"), row.names = FALSE)
write.csv(data.frame(gene = c(G, "4-gene score"), ICC = round(c(icc_gene, icc_score), 3)),
          file.path(RD, "U1_ICC_ab.csv"), row.names = FALSE)

cat("=== donor-level ===\n"); print(out)
cat("=== ICC ===\n"); print(read.csv(file.path(RD, "U1_ICC_ab.csv")))
