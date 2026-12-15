# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 04b_simulate_S2.R
# === BINF-6430 ACADEMIC HEADER END ===
# S2: binomial thinning of real DBA/2J samples (keeps real gene-gene correlation)
# Thinning implemented directly (same approach as seqgendiff::thin_2group for two groups)

base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

d  <- readRDS("data/processed/bottomly_filtered.rds")
d2 <- d$counts[, d$pheno$strain == "DBA/2J"]        # 11 samples, one strain = no true signal

# Simulate one dataset: 2n random D2 samples split into two groups, signal added by thinning
sim_S2 <- function(n, prop_de, seed, sd_lfc = 0.8) {
  set.seed(seed)
  sub <- d2[, sample(ncol(d2), 2 * n)]               # random samples, random group order
  sub <- sub[rowSums(sub) >= 10, ]
  G   <- nrow(sub)
  grp <- rep(c("A", "B"), each = n)

  # True effects: log2FC ~ N(0, sd_lfc) for DE genes, 0 for the rest
  de  <- sample(G, round(prop_de * G))
  lfc <- numeric(G)
  lfc[de] <- rnorm(length(de), 0, sd_lfc)

  # Binomial thinning: lower the group that should be relatively lower
  cts <- sub
  for (g in de) {
    if (lfc[g] < 0) {
      b <- grp == "B"; cts[g, b] <- rbinom(sum(b), cts[g, b], 2^lfc[g])
    } else {
      a <- grp == "A"; cts[g, a] <- rbinom(sum(a), cts[g, a], 2^(-lfc[g]))
    }
  }
  list(counts = cts, group = grp, truth = lfc != 0, lfc = lfc,
       n = n, prop_de = prop_de, seed = seed)
}

# Grid from the plan: n = 3, 5 (max with 11 D2 samples); 5%, 10%, 25% DE; 50 replicates
grid <- expand.grid(n = c(3, 5), prop_de = c(0.05, 0.10, 0.25), rep = 1:50)
outdir <- "data/processed/sims/S2"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  s <- sim_S2(g$n, g$prop_de, seed = 2000 + i)
  saveRDS(s, sprintf("%s/S2_n%02d_p%02d_rep%02d.rds", outdir, g$n, round(100 * g$prop_de), g$rep))
}

# Quick check of one dataset
ex <- readRDS(sprintf("%s/S2_n03_p10_rep01.rds", outdir))
cat("Datasets saved:", length(list.files(outdir)), "\n")
cat("Example: genes", nrow(ex$counts), "| samples", ncol(ex$counts),
    "| true DE genes", sum(ex$truth),
    "| |log2FC| of DE genes (median):", round(median(abs(ex$lfc[ex$truth])), 2), "\n")
