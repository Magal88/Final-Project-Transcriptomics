# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 01_load_data.R
# === BINF-6430 ACADEMIC HEADER END ===
## Phase 1 - Load, filter and explore the Bottomly data
suppressPackageStartupMessages({ library(edgeR); library(ggplot2) })

base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

counts <- as.matrix(read.table("data/raw/bottomly_count_table.txt",
                               header = TRUE, row.names = 1, check.names = FALSE))
pheno  <- read.table("data/raw/bottomly_phenodata.txt", header = TRUE, row.names = 1)
stopifnot(identical(colnames(counts), rownames(pheno)))     # same sample order
cat("Raw genes:", nrow(counts), "| samples:", ncol(counts), "\n")
print(table(strain = pheno$strain, batch = pheno$experiment.number))

## Paper's filter: total count across samples >= 10 (expect ~11,870)
keep   <- rowSums(counts) >= 10
counts <- counts[keep, ]
cat("Genes after filter:", nrow(counts), "(paper: 11,870)\n")

saveRDS(list(counts = counts, pheno = pheno), "data/processed/bottomly_filtered.rds")

## Library sizes
ls_df <- data.frame(sample = colnames(counts), libsize = colSums(counts) / 1e6,
                    strain = pheno$strain, batch = factor(pheno$experiment.number))
p_ls <- ggplot(ls_df, aes(reorder(sample, libsize), libsize, fill = strain)) +
  geom_col() + coord_flip() +
  labs(x = NULL, y = "Library size (million reads)", title = "Library sizes") + theme_bw()
ggsave("figures/fig_library_sizes.pdf", p_ls, width = 7, height = 5)

## PCA of log-CPM (TMM), coloured by strain and shaped by sequencing experiment (batch)
y   <- normLibSizes(DGEList(counts))          # TMM (calcNormFactors in older edgeR)
lcp <- cpm(y, log = TRUE)
pc  <- prcomp(t(lcp))
ve  <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
df  <- data.frame(pc$x[, 1:2], strain = pheno$strain, batch = factor(pheno$experiment.number))
p_pca <- ggplot(df, aes(PC1, PC2, colour = strain, shape = batch)) + geom_point(size = 3) +
  labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
       title = "PCA of log-CPM (TMM)") + theme_bw()
ggsave("figures/fig_pca_strain_batch.pdf", p_pca, width = 7, height = 5)

writeLines(capture.output(sessionInfo()), "tables/sessionInfo_load_data.txt")
