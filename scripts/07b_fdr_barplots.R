# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 07b_fdr_barplots.R
# === BINF-6430 ACADEMIC HEADER END ===
# Bar plots of observed FDR for the paper's 8 methods, one plot per sample size (S1)

suppressPackageStartupMessages(library(ggplot2))
base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

res <- readRDS("data/processed/sim_results_all.rds")
paper_methods <- c("edgeR_exact", "edgeR_GLM", "DESeq2", "voom", "baySeq", "EBSeq", "NOISeq", "SAMseq")

d <- res[!res$failed & res$cutoff == 0.05 & res$simulator == "S1" & res$method %in% paper_methods, ]
d$method <- factor(d$method, levels = paper_methods)

# Mean FDR and mean number of calls per method and n
s <- do.call(rbind, lapply(split(d, list(d$n, d$method), drop = TRUE), function(x)
  data.frame(n = x$n[1], method = x$method[1], FDR = mean(x$FDR), calls = mean(x$calls))))
s$label <- ifelse(s$calls == 0, "no calls", sprintf("%.3f", s$FDR))
write.csv(s, "tables/fdr_barplot_S1.csv", row.names = FALSE)

ymax <- max(s$FDR) * 1.15

# One plot per sample size
make_plot <- function(nn) {
  ggplot(s[s$n == nn, ], aes(method, FDR, fill = FDR > 0.05)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = label), vjust = -0.5, size = 3.5) +
    scale_fill_manual(values = c(`FALSE` = "steelblue", `TRUE` = "firebrick"),
                      labels = c("FDR <= 0.05", "FDR > 0.05"), name = NULL) +
    scale_y_continuous(limits = c(0, ymax)) +
    labs(x = "Method", y = "FDR", title = paste0("n = ", nn, " samples per group")) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
}
for (nn in c(3, 6, 12)) ggsave(sprintf("figures/fig_fdr_bar_S1_n%02d.pdf", nn), make_plot(nn), width = 7, height = 5)

# All three side by side
p_all <- ggplot(s, aes(method, FDR, fill = FDR > 0.05)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = label), vjust = -0.5, size = 3) +
  facet_wrap(~ factor(paste0("n = ", n, " samples per group"),
                      levels = paste0("n = ", c(3, 6, 12), " samples per group")), nrow = 1) +
  scale_fill_manual(values = c(`FALSE` = "steelblue", `TRUE` = "firebrick"),
                    labels = c("FDR <= 0.05", "FDR > 0.05"), name = NULL) +
  scale_y_continuous(limits = c(0, ymax)) +
  labs(x = "Method", y = "FDR") +
  theme_bw() +
  theme(strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
ggsave("figures/fig_fdr_bar_S1_all.pdf", p_all, width = 14, height = 5)
