# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 08_ppt_plots.R
# === BINF-6430 ACADEMIC HEADER END ===
# Plots for the presentation

suppressPackageStartupMessages(library(ggplot2))
base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

# Plot 3: FDR vs power (S1 simulations, paper methods)
res <- readRDS("data/processed/sim_results_all.rds")
paper_methods <- c("edgeR_exact", "edgeR_GLM", "DESeq2", "voom", "baySeq", "EBSeq", "NOISeq", "SAMseq")
d <- res[!res$failed & res$cutoff == 0.05 & res$simulator == "S1" & res$method %in% paper_methods, ]
s <- aggregate(cbind(FDR, TPR) ~ method + n, data = d, FUN = mean)
s$panel <- factor(paste0("n = ", s$n, " samples per group"),
                  levels = paste0("n = ", c(3, 6, 12), " samples per group"))

p3 <- ggplot(s, aes(FDR, TPR, colour = method)) +
  geom_point(size = 3.5) +
  geom_text(aes(label = method), vjust = -1, size = 3, show.legend = FALSE) +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = "FDR", y = "Power (TPR)") +
  theme_bw() +
  theme(strip.text = element_text(face = "bold"), legend.position = "none")
ggsave("figures/fig_ppt_FDR_vs_power.pdf", p3, width = 13, height = 4.5)

# Plots 1 and 2 need the Phase 6 results
if (file.exists("tables/null_comparisons.csv")) {

  # Plot 1: DE genes with and without batch
  b <- read.csv("tables/real_batch_design.csv")
  b1 <- data.frame(method = rep(b$method, 2),
                   design = rep(c("~ strain", "~ batch + strain"), each = nrow(b)),
                   calls = c(b$calls_no_batch, b$calls_with_batch))
  b1$design <- factor(b1$design, levels = c("~ strain", "~ batch + strain"))
  p1 <- ggplot(b1, aes(method, calls, fill = design)) +
    geom_col(position = "dodge", width = 0.75) +
    scale_fill_manual(values = c("steelblue", "darkorange"), name = "Design") +
    labs(x = "Method", y = "DE genes (padj <= 0.05)", title = "Bottomly: B6 vs D2") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  ggsave("figures/fig_ppt_batch_design.pdf", p1, width = 9, height = 5)

  # Plot 2: false positives in D2 vs D2
  nt <- read.csv("tables/null_comparisons.csv")
  n1 <- data.frame(method = rep(nt$method, 2),
                   comparison = rep(c("Balanced (mean of 20)", "Confounded with batch"), each = nrow(nt)),
                   FP = c(nt$balanced_mean_FP, nt$confounded_FP))
  p2 <- ggplot(n1, aes(method, FP, fill = comparison)) +
    geom_col(position = "dodge", width = 0.75) +
    scale_fill_manual(values = c("grey60", "firebrick"), name = NULL) +
    labs(x = "Method", y = "False positives (padj <= 0.05)", title = "D2 vs D2: no true DE genes") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
  ggsave("figures/fig_ppt_null_false_positives.pdf", p2, width = 9, height = 5)
}
