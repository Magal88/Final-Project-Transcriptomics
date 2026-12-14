# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 04_simulate_S1.R
# === BINF-6430 ACADEMIC HEADER END ===
# S1: paper-style negative binomial simulation (independent genes)
# Means and dispersions estimated from Bottomly (DBA/2J samples only)

suppressPackageStartupMessages(library(edgeR))
base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

d <- readRDS("data/processed/bottomly_filtered.rds")
counts <- d$counts
pheno  <- d$pheno

# Parameters from one strain only, so strain differences do not inflate dispersion
d2 <- counts[, pheno$strain == "DBA/2J"]
d2 <- d2[rowSums(d2) >= 10, ]
y  <- normLibSizes(DGEList(d2))
y  <- estimateDisp(y, design = matrix(1, ncol(d2), 1))

lib    <- median(colSums(d2))                     # common library size
params <- data.frame(gene = rownames(d2),
                     mu   = rowMeans(cpm(y)) * lib / 1e6,   # mean count per gene
                     disp = y$tagwise.dispersion)          # NB dispersion per gene
saveRDS(params, "data/processed/S1_params.rds")
cat("Genes with parameters:", nrow(params), "| library size:", round(lib), "\n")

# Mean-dispersion plot of the parameters used
pdf("figures/fig_S1_params_BCV.pdf", width = 6, height = 5)
plotBCV(y, main = "S1 parameters: dispersion vs abundance (DBA/2J)")
dev.off()

# Simulate one dataset: n samples per group, prop_de of genes DE (half up x2, half down x0.5)
sim_S1 <- function(n, prop_de, seed, G = 10000, fc = 2) {
  set.seed(seed)
  p    <- params[sample(nrow(params), G), ]
  de   <- sample(G, round(prop_de * G))
  up   <- de[seq_len(floor(length(de) / 2))]
  down <- setdiff(de, up)
  mu2  <- p$mu
  mu2[up]   <- mu2[up] * fc
  mu2[down] <- mu2[down] / fc
  m1  <- matrix(rnbinom(G * n, mu = p$mu, size = 1 / p$disp), G, n)
  m2  <- matrix(rnbinom(G * n, mu = mu2,  size = 1 / p$disp), G, n)
  cts <- cbind(m1, m2)
  rownames(cts) <- p$gene
  colnames(cts) <- c(paste0("A", seq_len(n)), paste0("B", seq_len(n)))
  list(counts = cts, group = rep(c("A", "B"), each = n),
       truth = seq_len(G) %in% de, n = n, prop_de = prop_de, seed = seed)
}

# Grid from the plan: n = 3, 6, 12; 5%, 10%, 25% DE genes; 50 replicates
grid <- expand.grid(n = c(3, 6, 12), prop_de = c(0.05, 0.10, 0.25), rep = 1:50)
outdir <- "data/processed/sims/S1"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  s <- sim_S1(g$n, g$prop_de, seed = 1000 + i)
  saveRDS(s, sprintf("%s/S1_n%02d_p%02d_rep%02d.rds", outdir, g$n, round(100 * g$prop_de), g$rep))
}

# Quick check of one dataset
ex <- readRDS(sprintf("%s/S1_n03_p10_rep01.rds", outdir))
cat("Datasets saved:", length(list.files(outdir)), "\n")
cat("Example: genes", nrow(ex$counts), "| samples", ncol(ex$counts),
    "| true DE genes", sum(ex$truth), "\n")
