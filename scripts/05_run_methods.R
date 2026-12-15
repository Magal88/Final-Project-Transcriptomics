# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 05_run_methods.R
# === BINF-6430 ACADEMIC HEADER END ===
# Phase 5: run all DE methods on one simulated dataset and score them against the truth
# Called by a SLURM array: one task = one dataset

base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)
source("scripts/03_de_methods.R")

# Which dataset this task handles
task  <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
files <- sort(c(list.files("data/processed/sims/S1", full.names = TRUE),
                list.files("data/processed/sims/S2", full.names = TRUE)))
f   <- files[task]
sim <- readRDS(f)
id  <- sub("\\.rds$", "", basename(f))
rep <- as.integer(sub(".*_rep", "", id))
cat("Task", task, "|", id, "\n")

# Paper's filter, applied the same way to every dataset
keep   <- rowSums(sim$counts) >= 10
counts <- sim$counts[keep, ]
truth  <- setNames(sim$truth[keep], rownames(counts))
group  <- sim$group

# Aim A4: counts scaled by TMM effective library size (the "pre-normalized" input)
y   <- normLibSizes(DGEList(counts))
eff <- y$samples$lib.size * y$samples$norm.factors
counts_tmm <- round(sweep(counts, 2, eff / mean(eff), "/"))
storage.mode(counts_tmm) <- "integer"

# Methods to run (baySeq only on replicates 1-10 because it is slow)
meths <- names(methods_list)
if (rep > 10) meths <- setdiff(meths, "baySeq")
res <- run_all(counts, group, methods = meths)
res_tmm <- run_all(counts_tmm, group, methods = c("edgeR_GLM", "voom", "DESeq2"))
names(res_tmm) <- paste0(names(res_tmm), "_TMMinput")
res <- c(res, res_tmm)

# AUROC from the score column (rank-based, no cut-off)
auroc <- function(score, truth) {
  ok <- !is.na(score); s <- score[ok]; t <- truth[ok]
  n1 <- sum(t); n0 <- sum(!t)
  if (n1 == 0 || n0 == 0) return(NA)
  (sum(rank(s)[t]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Score every method at three nominal FDR cut-offs
out <- do.call(rbind, lapply(names(res), function(m) {
  r <- res[[m]]$result
  if (is.null(r)) return(data.frame(method = m, cutoff = NA, calls = NA, FDR = NA, TPR = NA,
                                    AUROC = NA, seconds = res[[m]]$seconds, failed = TRUE))
  r <- r[match(rownames(counts), r$gene), ]
  a <- auroc(r$score, truth)
  do.call(rbind, lapply(c(0.01, 0.05, 0.10), function(cut) {
    called <- !is.na(r$padj) & r$padj <= cut
    R <- sum(called); V <- sum(called & !truth); S <- sum(called & truth)
    data.frame(method = m, cutoff = cut, calls = R, FDR = if (R > 0) V / R else 0,
               TPR = S / sum(truth), AUROC = a, seconds = res[[m]]$seconds, failed = FALSE)
  }))
}))

out <- cbind(dataset = id, simulator = substr(id, 1, 2), n = sim$n,
             prop_de = sim$prop_de, rep = rep, out)
dir.create("data/processed/results_sim", showWarnings = FALSE)
saveRDS(out, sprintf("data/processed/results_sim/%s.rds", id))
print(out[out$cutoff %in% 0.05 | out$failed, c("method", "calls", "FDR", "TPR", "AUROC", "seconds")],
      row.names = FALSE)
