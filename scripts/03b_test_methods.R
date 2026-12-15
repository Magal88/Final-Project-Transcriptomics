# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 03b_test_methods.R
# === BINF-6430 ACADEMIC HEADER END ===
# Test all DE method wrappers on the real data (B6 vs D2)

base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)
source("scripts/03_de_methods.R")

# Filtered data from Phase 1
d      <- readRDS("data/processed/bottomly_filtered.rds")
counts <- d$counts
group  <- d$pheno$strain
cat("Genes:", nrow(counts), "| samples:", ncol(counts), "\n")

# Run every method
res <- run_all(counts, group)
saveRDS(res, "data/processed/test_methods_full.rds")

# Check output format and summarise
summary_tab <- do.call(rbind, lapply(names(res), function(m) {
  r <- res[[m]]$result
  ok <- !is.null(r) && all(c("gene", "pvalue", "padj", "logFC", "score") %in% names(r))
  data.frame(method  = m,
             ran     = ok,
             genes   = if (ok) nrow(r) else NA,
             n_DE    = if (ok) sum(r$padj <= 0.05, na.rm = TRUE) else NA,
             seconds = round(res[[m]]$seconds, 1))
}))

print(summary_tab, row.names = FALSE)
write.csv(summary_tab, "tables/methods_test_full.csv", row.names = FALSE)

