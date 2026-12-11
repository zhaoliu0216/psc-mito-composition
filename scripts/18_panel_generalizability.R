# ---------------------------------------------------------------------------
# Part of the PSC mitochondrial-signature re-analysis.
# Run from the repository root: source("config.R") is invoked below.
# ---------------------------------------------------------------------------
source("config.R")

# Is the 4-gene panel unusually unstable, or are small panels unstable in general?
# Reference points: Gindin 20-gene PSC progression set, the 385-gene OXPHOS score,
# and 1,000 random 4-gene sets, all scored across the 12 biopsies (6 pairs).
suppressPackageStartupMessages({library(pROC)})
set.seed(20261210)
E  <- RAW_INPUT
OP <- OPRG_FILE
RD <- RESULTS

GINDIN <- c(EIF3E=-1, ARHGAP5=-1, AGRN=1, CEBPZOS=-1, CEP170B=1, SBNO2=1, EIF4A2=-1, NOTCH1=1,
            GRK2=1, HCFC1=1, CEBPZ=-1, PIEZO1=1, MCRS1=1, ACAP3=1, GOLGA3=1, TECPR1=1, FANCL=-1,
            AUH=-1, FLII=1, MICALL1=1)
G4 <- c("COX5A","PSAP","THBS1","COX8A")
oprg <- unique(trimws(read.csv(OP, stringsAsFactors = FALSE)[[1]]))

x <- read.csv(file.path(E,"GSE159676-data.csv"), check.names=FALSE, stringsAsFactors = FALSE)
sym <- x[[1]]; m <- as.matrix(x[,-1]); storage.mode(m) <- "double"
ii <- which(m>100); m[ii] <- log2(m[ii]); m[is.na(m)] <- 0
rs <- rowsum(m, group=sym, reorder=TRUE); rs <- rs/as.vector(table(sym)[rownames(rs)])
psc <- colnames(rs)[14:25]
sub <- rs[, psc]
z <- t(scale(t(sub)))

pair_r <- function(score) cor(score[1:6], score[7:12])

s4  <- colMeans(z[G4,])
gind_ok <- intersect(names(GINDIN), rownames(z))
sg <- colMeans(z[gind_ok, ] * GINDIN[gind_ok])
kk <- intersect(oprg, rownames(z))
sp <- colMeans(z[kk, ], na.rm = TRUE)

## random 4-gene sets
pool <- rownames(z)[apply(z, 1, function(v) all(is.finite(v)) && sd(v) > 0)]
rnd <- replicate(1000, {
  g <- sample(pool, 4); pair_r(colMeans(z[g, ]))
})

out <- data.frame(
  set = c("4-gene panel", "Gindin 20-gene", "OXPHOS 385-gene",
          "random 4-gene (median)", "random 4-gene (2.5%)", "random 4-gene (97.5%)"),
  r = round(c(pair_r(s4), pair_r(sg), pair_r(sp),
              median(rnd), quantile(rnd, .025), quantile(rnd, .975)), 3),
  n_genes = c(4, length(gind_ok), length(kk), 4, 4, 4))
print(out)
cat("\npercentile of the 4-gene panel within random 4-gene distribution:",
    round(mean(rnd <= pair_r(s4))*100, 1), "%\n")
cat("P(random 4-gene set has r <= 0.044):", round(mean(rnd <= pair_r(s4)), 3), "\n")
write.csv(out, file.path(RD,"U6_panel_vs_reference_sets.csv"), row.names = FALSE)
write.csv(data.frame(r=rnd), file.path(RD,"U6_random4_r_distribution.csv"), row.names = FALSE)
