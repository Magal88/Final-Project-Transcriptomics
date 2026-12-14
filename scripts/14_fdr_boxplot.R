# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 14_fdr_boxplot.R
# === BINF-6430 ACADEMIC HEADER END ===
# Boxplot of observed FDR across replicates (S1, paper methods)

suppressPackageStartupMessages(library(ggplot2))
base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

res <- readRDS("data/processed/sim_results_all.rds")
pm <- c("edgeR_exact", "edgeR_GLM", "DESeq2", "voom", "baySeq", "EBSeq", "NOISeq", "SAMseq")
d <- res[!res$failed & res$cutoff == 0.05 & res$simulator == "S1" & res$method %in% pm & res$calls > 0, ]
d$method <- factor(d$method, levels = pm)

p <- ggplot(d, aes(method, FDR, fill = method)) +
  geom_boxplot(outlier.size = 0.8) +
  facet_wrap(~ n, nrow = 1, labeller = labeller(n = function(v) paste0("n = ", v, " samples per group"))) +
  labs(x = "Method", y = "FDR") +
  theme_bw() +
  theme(legend.position = "none", strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("figures/fig_FDR_boxplot.pdf", p, width = 13, height = 5)
