# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 07_evaluate.R
# === BINF-6430 ACADEMIC HEADER END ===
# Phase 7: combine simulation results, compute metrics and make the main figures

suppressPackageStartupMessages(library(ggplot2))
base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

# Combine the 750 result files
res <- do.call(rbind, lapply(list.files("data/processed/results_sim", full.names = TRUE), readRDS))
saveRDS(res, "data/processed/sim_results_all.rds")
cat("Rows:", nrow(res), "| datasets:", length(unique(res$dataset)), "\n")
cat("Failed runs per method:\n"); print(table(res$method[res$failed]))

main <- c("edgeR_exact", "edgeR_GLM", "edgeR_QL", "voom", "voom_QW", "DESeq2", "DESeq2_apeglm",
          "dearseq", "Wilcoxon", "baySeq", "EBSeq", "NOISeq", "SAMseq")
ok <- res[!res$failed, ]
mean_na <- function(v) mean(v, na.rm = TRUE)

# Results at the nominal 5% FDR, main methods only
r5 <- ok[ok$cutoff == 0.05 & ok$method %in% main, ]
r5$method   <- factor(r5$method, levels = main)
r5$scenario <- factor(paste0(r5$simulator, ", n = ", r5$n),
                      levels = c("S1, n = 3", "S1, n = 6", "S1, n = 12", "S2, n = 3", "S2, n = 5"))
r5$pde <- paste0(100 * r5$prop_de, "% DE")

# Summary table: mean FDR, % of runs above 5%, TPR, AUROC, stability (SD of calls), time
f <- cbind(FDR, TPR, AUROC, calls, seconds) ~ simulator + n + prop_de + method
summ <- aggregate(f, r5, mean_na, na.action = na.pass)
summ$FDR_above_5pct <- aggregate(FDR ~ simulator + n + prop_de + method, r5, function(v) mean(v > 0.05))$FDR
summ$calls_SD       <- aggregate(calls ~ simulator + n + prop_de + method, r5, sd)$calls
summ[, c("FDR", "TPR", "AUROC", "FDR_above_5pct")] <- round(summ[, c("FDR", "TPR", "AUROC", "FDR_above_5pct")], 3)
write.csv(summ, "tables/sim_summary_FDR05.csv", row.names = FALSE)

# Compact view: averaged over % DE
comp <- aggregate(cbind(FDR, TPR) ~ simulator + n + method, summ, mean)
comp[, c("FDR", "TPR")] <- round(comp[, c("FDR", "TPR")], 3)
print(comp[order(comp$simulator, comp$n, comp$method), ], row.names = FALSE)

# (a) Observed FDR at nominal 5%
p1 <- ggplot(r5, aes(method, FDR)) +
  geom_boxplot(outlier.size = 0.3, fill = "grey90") +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "red") +
  facet_grid(pde ~ scenario) + coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "Observed FDR (nominal 5%)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
ggsave("figures/fig_sim_observed_FDR.pdf", p1, width = 14, height = 8)

# (b) Power (TPR) by sample size
tpr <- aggregate(TPR ~ simulator + n + pde + method, r5, mean)
p2 <- ggplot(tpr, aes(n, TPR, colour = method)) + geom_line() + geom_point() +
  facet_grid(pde ~ simulator) + scale_x_continuous(breaks = c(3, 5, 6, 12)) +
  labs(x = "Samples per group", y = "Power (TPR) at nominal 5% FDR", colour = NULL) + theme_bw()
ggsave("figures/fig_sim_power.pdf", p2, width = 10, height = 8)

# (c) FDR calibration: observed vs nominal cut-off
cal <- aggregate(FDR ~ simulator + n + cutoff + method, ok[ok$method %in% main, ], mean)
cal$scenario <- paste0(cal$simulator, ", n = ", cal$n)
p3 <- ggplot(cal, aes(cutoff, FDR, colour = method)) + geom_line() + geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  facet_wrap(~ scenario, nrow = 1) + scale_x_continuous(breaks = c(0.01, 0.05, 0.10)) +
  labs(x = "Nominal FDR", y = "Mean observed FDR", colour = NULL) + theme_bw()
ggsave("figures/fig_sim_FDR_calibration.pdf", p3, width = 16, height = 5)

# (d) AUROC (ranking quality, independent of any cut-off)
p4 <- ggplot(r5, aes(method, AUROC)) + geom_boxplot(outlier.size = 0.3, fill = "grey90") +
  facet_wrap(~ scenario, nrow = 1) +
  labs(x = NULL, y = "AUROC") +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
ggsave("figures/fig_sim_AUROC.pdf", p4, width = 16, height = 5)

# (e) Heatmaps: mean observed FDR and power per method and scenario
hm <- aggregate(cbind(FDR, TPR) ~ scenario + pde + method, r5, mean)
hm$cell <- paste0(hm$scenario, "\n", hm$pde)
p5 <- ggplot(hm, aes(cell, method, fill = FDR)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", FDR)), size = 2.5) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", midpoint = 0.05) +
  labs(x = NULL, y = NULL, fill = "Mean FDR", title = "Mean observed FDR (nominal 5%)") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7))
ggsave("figures/fig_sim_heatmap_FDR.pdf", p5, width = 14, height = 6)
p6 <- ggplot(hm, aes(cell, method, fill = TPR)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", TPR)), size = 2.5) +
  scale_fill_gradient(low = "white", high = "darkgreen", limits = c(0, 1)) +
  labs(x = NULL, y = NULL, fill = "Mean TPR", title = "Mean power (TPR) at nominal 5% FDR") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7))
ggsave("figures/fig_sim_heatmap_TPR.pdf", p6, width = 14, height = 6)

# (f) Aim A4: raw counts vs TMM-scaled input
a4 <- ok[ok$cutoff == 0.05 & ok$method %in% c("edgeR_GLM", "voom", "DESeq2",
                                              "edgeR_GLM_TMMinput", "voom_TMMinput", "DESeq2_TMMinput"), ]
a4$input  <- ifelse(grepl("_TMMinput", a4$method), "TMM-scaled input", "Raw counts")
a4$method <- sub("_TMMinput", "", a4$method)
a4s <- aggregate(cbind(FDR, TPR) ~ simulator + n + method + input, a4, mean)
a4s[, c("FDR", "TPR")] <- round(a4s[, c("FDR", "TPR")], 3)
write.csv(a4s, "tables/sim_A4_raw_vs_TMM.csv", row.names = FALSE)
cat("\nAim A4 (raw vs TMM-scaled input):\n"); print(a4s, row.names = FALSE)
p7 <- ggplot(a4s, aes(factor(n), FDR, colour = input, group = input)) + geom_point() + geom_line() +
  geom_hline(yintercept = 0.05, linetype = "dashed") + facet_grid(method ~ simulator, scales = "free_x") +
  labs(x = "Samples per group", y = "Mean observed FDR (nominal 5%)", colour = NULL) + theme_bw()
ggsave("figures/fig_sim_A4_raw_vs_TMM.pdf", p7, width = 8, height = 7)
