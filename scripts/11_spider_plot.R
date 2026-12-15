# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 11_spider_plot.R
# === BINF-6430 ACADEMIC HEADER END ===
# Spider (radar) plot of five performance metrics per method (S1, n = 6)

suppressPackageStartupMessages(library(ggplot2))
base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

res <- readRDS("data/processed/sim_results_all.rds")
paper_methods <- c("edgeR_exact", "edgeR_GLM", "DESeq2", "voom", "baySeq", "EBSeq", "NOISeq", "SAMseq")
x <- res[!res$failed & res$cutoff == 0.05 & res$simulator == "S1" & res$n == 6 & res$method %in% paper_methods, ]

# Mean of each metric per method
m <- aggregate(cbind(FDR, TPR, AUROC, seconds, calls) ~ method, data = x, FUN = mean)
cv <- aggregate(calls ~ method, data = x, FUN = function(v) sd(v) / mean(v))

# Scale every metric from 0 (worst) to 1 (best)
r01 <- function(v) (v - min(v)) / (max(v) - min(v))
m$`FDR control` <- pmax(0, 1 - pmax(m$FDR - 0.05, 0) / 0.10)
m$Power <- m$TPR
m$AUROC <- pmax(0, (m$AUROC - 0.5) / 0.5)
m$Speed <- r01(-log10(m$seconds))
m$Stability <- r01(-cv$calls[match(m$method, cv$method)])
axes <- c("FDR control", "Power", "AUROC", "Speed", "Stability")
write.csv(m[, c("method", axes)], "tables/spider_scores_n6.csv", row.names = FALSE)

# Long format: one row per method and axis
rd <- do.call(rbind, lapply(seq_len(nrow(m)), function(i)
  data.frame(method = m$method[i], axis = seq_along(axes), value = unlist(m[i, axes]))))
rd$method <- factor(rd$method, levels = paper_methods)

# Polar coordinates with straight lines between axes
coord_radar <- function() ggproto("CoordRadar", CoordPolar, theta = "x", r = "y",
                                  start = 0, direction = 1, is_linear = function(coord) TRUE)

spider <- function(data) {
  ggplot(data, aes(axis, value, group = method, colour = method, fill = method)) +
    geom_polygon(alpha = 0.15, linewidth = 0.8) +
    geom_point(size = 1.8) +
    coord_radar() +
    scale_x_continuous(breaks = seq_along(axes), labels = axes, limits = c(1, length(axes) + 1)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0.25, 0.5, 0.75, 1), labels = NULL) +
    labs(x = NULL, y = NULL) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.x = element_text(size = 10, face = "bold"))
}

# Version 1: all methods in one spider
p1 <- spider(rd) + labs(title = "Method profiles (n = 6 samples per group)", colour = NULL, fill = NULL) +
  theme(legend.position = "right")
ggsave("figures/fig_spider_all.pdf", p1, width = 8, height = 6.5)

# Version 2: one spider per method
p2 <- spider(rd) + facet_wrap(~ method, nrow = 2) +
  labs(title = "Method profiles (n = 6 samples per group)") +
  theme(legend.position = "none", strip.text = element_text(face = "bold", size = 11),
        axis.text.x = element_text(size = 7))
ggsave("figures/fig_spider_facets.pdf", p2, width = 13, height = 7)
