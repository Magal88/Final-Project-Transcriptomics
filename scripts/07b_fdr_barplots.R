# Bar plots of observed FDR (nominal 5%) for the paper's 8 methods, one plot per sample size (S1)

suppressPackageStartupMessages(library(ggplot2))
base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

res <- readRDS("data/processed/sim_results_all.rds")
paper_methods <- c("edgeR_exact", "edgeR_GLM", "DESeq2", "voom", "baySeq", "EBSeq", "NOISeq", "SAMseq")

d <- res[!res$failed & res$cutoff == 0.05 & res$simulator == "S1" & res$method %in% paper_methods, ]
d$method <- factor(d$method, levels = paper_methods)

# Mean FDR, standard error and mean number of calls per method and n (averaged over % DE)
s <- do.call(rbind, lapply(split(d, list(d$n, d$method), drop = TRUE), function(x)
  data.frame(n = x$n[1], method = x$method[1], FDR = mean(x$FDR),
             SE = sd(x$FDR) / sqrt(nrow(x)), calls = mean(x$calls))))
s$label <- ifelse(s$calls == 0, "no calls", sprintf("%.3f", s$FDR))
write.csv(s, "tables/fdr_barplot_S1.csv", row.names = FALSE)
print(s[order(s$n, s$method), c("n", "method", "FDR", "SE", "calls")], row.names = FALSE)

# One plot per sample size
make_plot <- function(nn) {
  x <- s[s$n == nn, ]
  ggplot(x, aes(method, FDR, fill = FDR > 0.05)) +
    geom_col(width = 0.7) +
    geom_errorbar(aes(ymin = pmax(FDR - SE, 0), ymax = FDR + SE), width = 0.2) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "red") +
    geom_text(aes(label = label, y = FDR + SE), vjust = -0.5, size = 3.5) +
    scale_fill_manual(values = c(`FALSE` = "steelblue", `TRUE` = "firebrick"),
                      labels = c("Controls FDR (<= 5%)", "Above 5%"), name = NULL) +
    scale_y_continuous(limits = c(0, max(s$FDR + s$SE) * 1.15)) +
    labs(x = NULL, y = "Mean observed FDR (nominal 5%)",
         title = paste0("S1 (paper-style simulation), n = ", nn, " per group")) +
    theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
}
for (nn in c(3, 6, 12)) ggsave(sprintf("figures/fig_fdr_bar_S1_n%02d.pdf", nn), make_plot(nn), width = 7, height = 5)

# All three side by side
p_all <- ggplot(s, aes(method, FDR, fill = FDR > 0.05)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = pmax(FDR - SE, 0), ymax = FDR + SE), width = 0.2) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "red") +
  geom_text(aes(label = label, y = FDR + SE), vjust = -0.5, size = 3) +
  facet_wrap(~ paste0("n = ", n, " per group"), nrow = 1) +
  scale_fill_manual(values = c(`FALSE` = "steelblue", `TRUE` = "firebrick"),
                    labels = c("Controls FDR (<= 5%)", "Above 5%"), name = NULL) +
  labs(x = NULL, y = "Mean observed FDR (nominal 5%)", title = "S1 (paper-style simulation)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
ggsave("figures/fig_fdr_bar_S1_all.pdf", p_all, width = 14, height = 5)
