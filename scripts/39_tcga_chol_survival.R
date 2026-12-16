# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root; config.R resolves all paths.
# ---------------------------------------------------------------------------
source("config.R")

# TCGA-CHOL: is the apparent prognostic value of the bulk OXPHOS score compositional?
suppressPackageStartupMessages({library(survival); library(nnls); library(Seurat); library(Matrix)})
set.seed(20261210)
D   <- TCGA_CHOL_DIR
RD  <- RESULTS
OP  <- OPRG_FILE
ATL <- file.path(RD, "psc_scrna_atlas_qc2.rds")

ex <- read.delim(file.path(D, "data_mrna_seq_v2_rsem_zscores_ref_all_samples.txt"),
                 check.names = FALSE, stringsAsFactors = FALSE)
ex <- ex[!duplicated(ex$Hugo_Symbol) & ex$Hugo_Symbol != "", ]
rownames(ex) <- ex$Hugo_Symbol
mat <- as.matrix(ex[, -(1:2)]); storage.mode(mat) <- "double"
cat("expression dim:", dim(mat), "\n")
tum <- grep("-01$", colnames(mat), value = TRUE)
cat("tumour samples:", length(tum), " normal:", sum(grepl("-11$", colnames(mat))), "\n")

cl <- read.delim(file.path(D, "data_clinical_patient.txt"), comment.char = "#",
                 check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("OS_MONTHS", "OS_STATUS") %in% names(cl))) {
  cat("available columns:\n"); print(names(cl)); stop("OS columns not found")
}
cl$OS_MONTHS <- as.numeric(cl$OS_MONTHS)
cl$event <- ifelse(grepl("^1", cl$OS_STATUS), 1, 0)

samp <- read.delim(file.path(D, "data_clinical_sample.txt"), comment.char = "#",
                   check.names = FALSE, stringsAsFactors = FALSE)
pat_of <- setNames(samp$PATIENT_ID, samp$SAMPLE_ID)

oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))
kk <- intersect(oprg, rownames(mat))
M <- mat[, tum]
score <- colMeans(M[kk, ], na.rm = TRUE)

# deconvolution with the 8-donor PSC atlas (same marker rule as the main analysis)
obj <- readRDS(ATL); obj <- JoinLayers(obj)
ct <- obj$celltype; keep <- names(table(ct))[table(ct) >= 50]
X <- GetAssayData(obj, assay = "RNA", layer = "data")
sig <- sapply(keep, function(k) Matrix::rowMeans(X[, ct == k, drop = FALSE]))
spec <- sapply(colnames(sig), function(k) sig[, k] - apply(sig[, setdiff(colnames(sig), k), drop = FALSE], 1, max))
markers <- unique(unlist(lapply(colnames(sig), function(k) names(sort(spec[, k], decreasing = TRUE))[1:60])))
gm <- intersect(markers, rownames(M))
S <- sig[gm, ]; B <- M[gm, ]
S <- t(scale(t(S))); S[is.na(S)] <- 0
B <- t(scale(t(B))); B[is.na(B)] <- 0
frac <- sapply(seq_len(ncol(B)), function(j) { a <- nnls(S, B[, j])$x; a / sum(a) })
colnames(frac) <- colnames(B); rownames(frac) <- colnames(S)
hep <- frac["Hepatocyte", ]

df <- data.frame(sample = tum, patient = unname(pat_of[tum]), score = score, hep = hep)
df <- merge(df, cl[, c("PATIENT_ID", "OS_MONTHS", "event")], by.x = "patient", by.y = "PATIENT_ID")
df <- df[!is.na(df$OS_MONTHS) & df$OS_MONTHS > 0, ]
cat("patients with survival:", nrow(df), " events:", sum(df$event), "\n")

df$score_z <- as.numeric(scale(df$score))
df$hep_z   <- as.numeric(scale(df$hep))
cat("rho(score, hepatocyte) =", round(cor(df$score, df$hep, method = "spearman"), 3), "\n")

cox1 <- coxph(Surv(OS_MONTHS, event) ~ score_z, data = df)
cox2 <- coxph(Surv(OS_MONTHS, event) ~ score_z + hep_z, data = df)
pr <- function(m, lab) {
  s <- summary(m)
  cat(sprintf("%-28s HR/SD = %.2f (95%% CI %.2f-%.2f)  P = %.3g  C = %.2f\n",
              lab, s$coefficients[1, 2], exp(confint(m))[1, 1], exp(confint(m))[1, 2],
              s$coefficients[1, 5], s$concordance[1]))
}
pr(cox1, "score alone")
pr(cox2, "score adjusted for hep")
cat("\nhepatocyte term in adjusted model: HR/SD =",
    round(exp(coef(cox2))[2], 2), " P =", signif(summary(cox2)$coefficients[2, 5], 3), "\n")
write.csv(df, file.path(RD, "U11_TCGA_CHOL_survival.csv"), row.names = FALSE)
cat("saved U11_TCGA_CHOL_survival.csv\n")
