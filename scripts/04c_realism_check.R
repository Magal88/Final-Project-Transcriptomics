# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 04c_realism_check.R
# === BINF-6430 ACADEMIC HEADER END ===
# Realism check: gene-gene correlation in real data vs S1 and S2

suppressPackageStartupMessages({ library(edgeR); library(ggplot2) })
base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

# Three sources with a similar number of samples (10-12)
d  <- readRDS("data/processed/bottomly_filtered.rds")
d2 <- d$counts[, d$pheno$strain == "DBA/2J"]                              # real, 11 samples
s1 <- readRDS("data/processed/sims/S1/S1_n06_p10_rep01.rds")$counts       # S1, 12 samples
s2 <- readRDS("data/processed/sims/S2/S2_n05_p10_rep01.rds")$counts       # S2, 10 samples

# Pairwise Pearson correlations of log-CPM for 2,000 random genes
cor_dist <- function(m, label, k = 2000, seed = 1) {
  set.seed(seed)
  m  <- m[rowSums(m) >= 10, ]
  lc <- cpm(normLibSizes(DGEList(m)), log = TRUE)
  lc <- lc[sample(nrow(lc), min(k, nrow(lc))), ]
  r  <- cor(t(lc))
  data.frame(source = label, r = r[upper.tri(r)])
}

cd <- rbind(cor_dist(d2, "Real data (DBA/2J, 11 samples)"),
            cor_dist(s1, "S1 independent NB (12 samples)"),
            cor_dist(s2, "S2 binomial thinning (10 samples)"))

# Summary: spread of correlations
summ <- do.call(rbind, lapply(split(cd$r, cd$source), function(v)
  data.frame(sd = round(sd(v), 3), mean_abs_r = round(mean(abs(v)), 3),
             q95_abs_r = round(quantile(abs(v), 0.95), 3))))
summ$source <- rownames(summ)
print(summ, row.names = FALSE)
write.csv(summ, "tables/realism_correlation_summary.csv", row.names = FALSE)

# Density plot
p <- ggplot(cd, aes(r, colour = source)) +
  geom_density(linewidth = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Pairwise gene-gene correlation (log-CPM)", y = "Density", colour = NULL,
       title = "Gene-gene correlation: real data vs simulators") +
  theme_bw() + theme(legend.position = "bottom", legend.direction = "vertical")
ggsave("figures/fig_realism_correlation.pdf", p, width = 7, height = 5.5)
