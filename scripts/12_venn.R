# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 12_venn.R
# === BINF-6430 ACADEMIC HEADER END ===
# Venn diagrams of DE genes (padj <= 0.05) on the real data

suppressPackageStartupMessages({ library(ggplot2); library(ggVennDiagram) })
base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)

x <- readRDS("data/processed/test_methods_full.rds")

# Find the results table (gene, padj) inside each method's output
get_df <- function(e) {
  if (is.data.frame(e) && all(c("gene", "padj") %in% names(e))) return(e)
  if (is.list(e)) for (k in e) { r <- get_df(k); if (!is.null(r)) return(r) }
  NULL
}
get_sig <- function(m) { t <- get_df(x[[m]]); t$gene[!is.na(t$padj) & t$padj <= 0.05] }

make_venn <- function(methods, title, file) {
  sets <- lapply(methods, get_sig)
  names(sets) <- methods
  p <- ggVennDiagram(sets, label = "count", label_alpha = 0, set_size = 4.5) +
    scale_fill_gradient(low = "white", high = "steelblue", name = "Genes") +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    labs(title = title) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(file, p, width = 8, height = 6.5)
}

make_venn(c("DESeq2", "edgeR_GLM", "voom", "EBSeq"),
          "DE genes in Bottomly (B6 vs D2)", "figures/fig_venn_main_methods.pdf")

make_venn(c("DESeq2", "edgeR_GLM", "NOISeq", "SAMseq"),
          "Parametric vs non-parametric methods", "figures/fig_venn_param_vs_nonparam.pdf")
