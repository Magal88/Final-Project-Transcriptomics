#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 22_simulation_calibration.R
# === BINF-6430 ACADEMIC HEADER END ===

options(stringsAsFactors = FALSE, warn = 1)

set.seed(6430)

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
})

# ============================================================
# 1. Configuration
# ============================================================

input_file <- "data/processed/bottomly_filtered.rds"

mapping_file <- paste0(
  "tables/reviewer_validation/simulation_inventory/",
  "bottomly_strain_mapping.csv"
)

data_dir <- paste0(
  "data/processed/reviewer_validation/",
  "simulation_v2/calibration"
)

table_dir <- paste0(
  "tables/reviewer_validation/",
  "simulation_calibration"
)

figure_dir <- paste0(
  "figures/reviewer_validation/",
  "simulation_calibration"
)

for (d in c(data_dir, table_dir, figure_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

stopifnot(
  file.exists(input_file),
  file.exists(mapping_file)
)

cat("====================================================\n")
cat("BINF-6430 SIMULATION CALIBRATION\n")
cat("Authors: Magali Eisik and Md Tariqul Islam\n")
cat("====================================================\n")

# ============================================================
# 2. Load and validate Bottomly input
# ============================================================

x <- readRDS(input_file)

counts <- as.matrix(x$counts)
pheno <- as.data.frame(x$pheno)

mapping <- read.csv(mapping_file)

stopifnot(
  nrow(counts) == 11870L,
  ncol(counts) == 21L,
  identical(colnames(counts), rownames(pheno)),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts)),
  !anyDuplicated(mapping$sample),
  nrow(mapping) == ncol(counts),
  !anyNA(counts),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == floor(counts))
)

idx <- match(colnames(counts), mapping$sample)

stopifnot(!anyNA(idx))

mapping <- mapping[idx, , drop = FALSE]

stopifnot(
  identical(
    as.character(mapping$sample),
    colnames(counts)
  ),
  identical(
    as.character(mapping$original_strain),
    as.character(pheno$strain)
  ),
  identical(
    as.character(mapping$batch),
    as.character(pheno$experiment.number)
  )
)

strain <- factor(
  mapping$standardized_strain,
  levels = c("B6", "D2")
)

stopifnot(
  !anyNA(strain),
  sum(strain == "B6") == 10L,
  sum(strain == "D2") == 11L
)

# ============================================================
# 3. Select DBA/2J samples
# ============================================================

d2_counts <- counts[, strain == "D2", drop = FALSE]

d2_pheno <- pheno[strain == "D2", , drop = FALSE]

d2_pheno$batch <- factor(
  d2_pheno$experiment.number
)

stopifnot(
  ncol(d2_counts) == 11L,
  identical(
    colnames(d2_counts),
    rownames(d2_pheno)
  ),
  !anyNA(d2_pheno$batch),
  nlevels(d2_pheno$batch) == 3L
)

cat("\n===== DBA/2J CALIBRATION SUBSET =====\n")
cat("Genes before filtering:", nrow(d2_counts), "\n")
cat("Samples:", ncol(d2_counts), "\n")

print(table(d2_pheno$batch))

# ============================================================
# 4. Expression filtering
# ============================================================

gene_total <- rowSums(d2_counts)

keep <- gene_total >= 10

cal_counts <- d2_counts[keep, , drop = FALSE]

stopifnot(
  nrow(cal_counts) >= 10000L,
  all(rowSums(cal_counts) >= 10),
  all(colSums(cal_counts) > 0)
)

filter_audit <- data.frame(
  gene = rownames(d2_counts),
  total_D2_count = gene_total,
  retained = keep
)

write.csv(
  filter_audit,
  file.path(table_dir, "gene_filtering_audit.csv"),
  row.names = FALSE
)

cat("Genes after filtering:", nrow(cal_counts), "\n")
cat("Genes removed:", sum(!keep), "\n")

# ============================================================
# 5. TMM normalization
# ============================================================

y <- DGEList(counts = cal_counts)

y <- if (
  "normLibSizes" %in% getNamespaceExports("edgeR")
) {
  edgeR::normLibSizes(y, method = "TMM")
} else {
  edgeR::calcNormFactors(y, method = "TMM")
}

effective_lib <- with(
  y$samples,
  lib.size * norm.factors
)

stopifnot(
  all(is.finite(effective_lib)),
  all(effective_lib > 0)
)

reference_lib <- median(effective_lib)

normalized_cpm <- cpm(
  y,
  normalized.lib.sizes = TRUE,
  log = FALSE
)

mu <- rowMeans(normalized_cpm) *
  reference_lib / 1e6

stopifnot(
  all(is.finite(mu)),
  all(mu > 0)
)

sample_summary <- data.frame(
  sample = colnames(cal_counts),
  strain = "DBA/2J",
  batch = d2_pheno$batch,
  original_library_size = colSums(d2_counts),
  retained_library_size = y$samples$lib.size,
  TMM_factor = y$samples$norm.factors,
  effective_library_size = effective_lib,
  detected_genes = colSums(cal_counts > 0),
  zero_fraction = colMeans(cal_counts == 0)
)

write.csv(
  sample_summary,
  file.path(table_dir, "calibration_sample_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 6. Construct calibration designs
# ============================================================

design_intercept <- model.matrix(
  ~ 1,
  data = d2_pheno
)

design_batch <- model.matrix(
  ~ batch,
  data = d2_pheno
)

stopifnot(
  qr(design_intercept)$rank == ncol(design_intercept),
  qr(design_batch)$rank == ncol(design_batch)
)

design_summary <- data.frame(
  model = c("Intercept only", "Batch adjusted"),
  samples = ncol(cal_counts),
  coefficients = c(
    ncol(design_intercept),
    ncol(design_batch)
  ),
  rank = c(
    qr(design_intercept)$rank,
    qr(design_batch)$rank
  ),
  residual_df = c(
    nrow(design_intercept) -
      qr(design_intercept)$rank,
    nrow(design_batch) -
      qr(design_batch)$rank
  )
)

write.csv(
  design_summary,
  file.path(table_dir, "calibration_design_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 7. Estimate negative-binomial dispersions
# ============================================================

cat("\n===== ESTIMATING DISPERSIONS =====\n")

cat("Model 1: Intercept only\n")

time_intercept <- system.time({

  fit_intercept <- estimateDisp(
    y,
    design = design_intercept,
    robust = TRUE
  )

})

cat("Model 2: Batch adjusted\n")

time_batch <- system.time({

  fit_batch <- estimateDisp(
    y,
    design = design_batch,
    robust = TRUE
  )

})

phi_intercept <- fit_intercept$tagwise.dispersion
phi_batch <- fit_batch$tagwise.dispersion

stopifnot(
  length(phi_intercept) == nrow(cal_counts),
  length(phi_batch) == nrow(cal_counts)
)

valid_intercept <- is.finite(phi_intercept) &
  phi_intercept > 0

valid_batch <- is.finite(phi_batch) &
  phi_batch > 0

valid_mu <- is.finite(mu) & mu > 0

valid <- valid_intercept & valid_batch & valid_mu

stopifnot(sum(valid) >= 10000L)

# ============================================================
# 8. Gene-specific calibration parameters
# ============================================================

parameters <- data.frame(
  gene = rownames(cal_counts),
  mean_reference_count = mu,
  mean_raw_count = rowMeans(cal_counts),
  observed_raw_variance = apply(cal_counts, 1, var),
  zero_fraction = rowMeans(cal_counts == 0),
  dispersion_intercept = phi_intercept,
  dispersion_batch = phi_batch,
  valid_calibration = valid
)

parameters$NB_size_intercept <- NA_real_
parameters$NB_size_batch <- NA_real_
parameters$NB_variance_intercept <- NA_real_
parameters$NB_variance_batch <- NA_real_
parameters$dispersion_ratio <- NA_real_

parameters$NB_size_intercept[valid] <-
  1 / phi_intercept[valid]

parameters$NB_size_batch[valid] <-
  1 / phi_batch[valid]

parameters$NB_variance_intercept[valid] <-
  mu[valid] +
  phi_intercept[valid] * mu[valid]^2

parameters$NB_variance_batch[valid] <-
  mu[valid] +
  phi_batch[valid] * mu[valid]^2

parameters$dispersion_ratio[valid] <-
  phi_batch[valid] / phi_intercept[valid]

write.csv(
  parameters,
  file.path(table_dir, "gene_calibration_parameters.csv"),
  row.names = FALSE
)

valid_parameters <- parameters[
  parameters$valid_calibration,
  ,
  drop = FALSE
]

stopifnot(
  all(is.finite(valid_parameters$NB_size_intercept)),
  all(is.finite(valid_parameters$NB_size_batch)),
  all(valid_parameters$NB_size_intercept > 0),
  all(valid_parameters$NB_size_batch > 0)
)

# ============================================================
# 9. Dispersion sensitivity summary
# ============================================================

dispersion_summary <- data.frame(
  model = c("Intercept only", "Batch adjusted"),
  common_dispersion = c(
    fit_intercept$common.dispersion,
    fit_batch$common.dispersion
  ),
  median_tagwise_dispersion = c(
    median(phi_intercept[valid]),
    median(phi_batch[valid])
  ),
  mean_tagwise_dispersion = c(
    mean(phi_intercept[valid]),
    mean(phi_batch[valid])
  ),
  median_BCV = c(
    median(sqrt(phi_intercept[valid])),
    median(sqrt(phi_batch[valid]))
  ),
  elapsed_seconds = c(
    unname(time_intercept["elapsed"]),
    unname(time_batch["elapsed"])
  )
)

write.csv(
  dispersion_summary,
  file.path(table_dir, "dispersion_model_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 10. Save independent S1 and S2 calibration objects
# ============================================================

s1_calibration <- list(
  parameters = valid_parameters,
  reference_library_size = reference_lib,
  effective_library_sizes = effective_lib,
  sample_metadata = sample_summary,
  primary_dispersion = "dispersion_intercept",
  sensitivity_dispersion = "dispersion_batch",
  calibration_strain = "DBA/2J",
  seed = 6430L,
  provenance = "Local simulation extension v2"
)

saveRDS(
  s1_calibration,
  file.path(data_dir, "S1_NB_calibration.rds"),
  compress = "gzip"
)

# Retain the full D2 subset for S2.
# Replicate-specific filtering occurs during generation.

s2_calibration <- list(
  counts = d2_counts,
  pheno = d2_pheno,
  filtered_counts = cal_counts,
  calibration_strain = "DBA/2J",
  seed = 6430L,
  provenance = "Local simulation extension v2"
)

saveRDS(
  s2_calibration,
  file.path(data_dir, "S2_empirical_calibration.rds"),
  compress = "gzip"
)

# ============================================================
# 11. Calibration summary
# ============================================================

summary_table <- data.frame(
  metric = c(
    "Original Bottomly genes",
    "Original Bottomly samples",
    "DBA/2J calibration samples",
    "Calibration batches",
    "Genes before D2 filtering",
    "Genes after D2 filtering",
    "Genes removed",
    "Valid S1 calibration genes",
    "Invalid calibration genes",
    "Reference effective library size",
    "Median reference gene count",
    "Common dispersion intercept",
    "Common dispersion batch",
    "Median dispersion intercept",
    "Median dispersion batch",
    "Median batch/intercept dispersion ratio",
    "Percent genes with reduced dispersion",
    "Intercept residual df",
    "Batch-adjusted residual df"
  ),
  value = c(
    nrow(counts),
    ncol(counts),
    ncol(d2_counts),
    nlevels(d2_pheno$batch),
    nrow(d2_counts),
    nrow(cal_counts),
    sum(!keep),
    sum(valid),
    sum(!valid),
    reference_lib,
    median(mu[valid]),
    fit_intercept$common.dispersion,
    fit_batch$common.dispersion,
    median(phi_intercept[valid]),
    median(phi_batch[valid]),
    median(phi_batch[valid] / phi_intercept[valid]),
    100 * mean(phi_batch[valid] < phi_intercept[valid]),
    design_summary$residual_df[1],
    design_summary$residual_df[2]
  )
)

write.csv(
  summary_table,
  file.path(table_dir, "simulation_calibration_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 12. Publication-quality calibration figures
# ============================================================

theme_publication <- theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

save_figure <- function(plot, filename, width = 8, height = 6) {

  ggsave(
    filename = file.path(
      figure_dir,
      paste0(filename, ".png")
    ),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      figure_dir,
      paste0(filename, ".pdf")
    ),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )
}

# Figure 1: Calibration library sizes

p1 <- ggplot(
  sample_summary,
  aes(
    x = sample,
    y = effective_library_size / 1e6,
    fill = batch
  )
) +
  geom_col(width = 0.75) +
  scale_fill_manual(
    values = c("#4477AA", "#228833", "#CC6677")
  ) +
  labs(
    title = "DBA/2J effective library sizes",
    x = "Biological sample",
    y = "Effective library size (millions)",
    fill = "Batch"
  ) +
  theme_publication +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

save_figure(p1, "Figure_01_calibration_library_sizes")

# Figure 2: Mean-dispersion relationship

p2 <- ggplot(
  valid_parameters,
  aes(
    x = mean_reference_count,
    y = dispersion_intercept
  )
) +
  geom_point(
    alpha = 0.2,
    size = 0.7,
    color = "#4477AA"
  ) +
  geom_hline(
    yintercept = fit_intercept$common.dispersion,
    linetype = "dashed",
    color = "#CC6677"
  ) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    title = "Negative-binomial calibration",
    subtitle = "Intercept-only tagwise dispersion estimates",
    x = "Mean count at reference library size",
    y = "Tagwise dispersion"
  ) +
  theme_publication

save_figure(p2, "Figure_02_mean_dispersion")

# Figure 3: Dispersion comparison

p3 <- ggplot(
  valid_parameters,
  aes(
    x = dispersion_intercept,
    y = dispersion_batch
  )
) +
  geom_point(
    alpha = 0.25,
    size = 0.7,
    color = "#228833"
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "#CC6677"
  ) +
  scale_x_log10() +
  scale_y_log10() +
  coord_equal() +
  labs(
    title = "Sensitivity of dispersion to batch adjustment",
    x = "Intercept-only dispersion",
    y = "Batch-adjusted dispersion"
  ) +
  theme_publication

save_figure(p3, "Figure_03_dispersion_comparison")

# Figure 4: Dispersion ratio distribution

p4 <- ggplot(
  valid_parameters,
  aes(x = log2(dispersion_ratio))
) +
  geom_histogram(
    bins = 60,
    fill = "#4477AA",
    color = "white"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "#CC6677"
  ) +
  labs(
    title = "Distribution of dispersion changes",
    x = "Log2(batch-adjusted / intercept-only dispersion)",
    y = "Number of genes"
  ) +
  theme_publication

save_figure(p4, "Figure_04_dispersion_ratio")

# Figure 5: Model-implied mean-variance relationship

p5 <- ggplot(
  valid_parameters,
  aes(
    x = mean_reference_count,
    y = NB_variance_intercept
  )
) +
  geom_point(
    alpha = 0.2,
    size = 0.7,
    color = "#4477AA"
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "#CC6677"
  ) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    title = "Model-implied negative-binomial variance",
    subtitle = "Dashed line represents the Poisson variance",
    x = "Expected count",
    y = "Expected variance"
  ) +
  theme_publication

save_figure(p5, "Figure_05_NB_mean_variance")

# Figure 6: Expression sparsity

p6 <- ggplot(
  valid_parameters,
  aes(
    x = mean_reference_count,
    y = zero_fraction
  )
) +
  geom_point(
    alpha = 0.2,
    size = 0.7,
    color = "#228833"
  ) +
  scale_x_log10() +
  labs(
    title = "Expression abundance and observed sparsity",
    x = "Mean count at reference library size",
    y = "Fraction of zero-count samples"
  ) +
  theme_publication

save_figure(p6, "Figure_06_expression_sparsity")

# ============================================================
# 13. Calibration integrity and provenance
# ============================================================

s1_path <- file.path(
  data_dir,
  "S1_NB_calibration.rds"
)

s2_path <- file.path(
  data_dir,
  "S2_empirical_calibration.rds"
)

s1_check <- readRDS(s1_path)
s2_check <- readRDS(s2_path)

stopifnot(
  nrow(s1_check$parameters) >= 10000L,
  !anyDuplicated(s1_check$parameters$gene),
  identical(s2_check$counts, d2_counts),
  identical(
    colnames(s2_check$counts),
    rownames(s2_check$pheno)
  )
)

checksum_paths <- c(
  input_file,
  mapping_file,
  s1_path,
  s2_path
)

checksums <- tools::md5sum(checksum_paths)

write.csv(
  data.frame(
    file = names(checksums),
    md5 = unname(checksums)
  ),
  file.path(table_dir, "calibration_checksums.csv"),
  row.names = FALSE
)

packages <- c(
  "edgeR",
  "limma",
  "ggplot2",
  "statmod"
)

write.csv(
  data.frame(
    package = packages,
    version = vapply(
      packages,
      function(p) as.character(packageVersion(p)),
      character(1)
    )
  ),
  file.path(table_dir, "package_versions.csv"),
  row.names = FALSE
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(table_dir, "sessionInfo.txt")
)

writeLines(
  c(
    paste("Execution date:", Sys.time()),
    "Simulation version: Local extension v2",
    "Calibration strain: DBA/2J",
    "Calibration seed: 6430",
    "D2 calibration filter: total count >= 10",
    "Normalization: TMM",
    "Dispersion estimation: edgeR estimateDisp",
    "Robust estimation: TRUE",
    "Primary S1 model: intercept only",
    "Sensitivity S1 model: batch adjusted",
    "S2 retains full D2 count matrix and metadata",
    "Historical HPC simulation files are not modified",
    "New calibration is not exact historical reproduction",
    paste("OMP_NUM_THREADS:", Sys.getenv("OMP_NUM_THREADS")),
    paste("OPENBLAS_NUM_THREADS:", Sys.getenv("OPENBLAS_NUM_THREADS")),
    paste("MKL_NUM_THREADS:", Sys.getenv("MKL_NUM_THREADS"))
  ),
  file.path(table_dir, "calibration_parameters.txt")
)

# ============================================================
# 14. Final reporting
# ============================================================

cat("\n===== CALIBRATION DESIGN =====\n")

print(design_summary, row.names = FALSE)

cat("\n===== DISPERSION MODEL SUMMARY =====\n")

print(dispersion_summary, row.names = FALSE)

cat("\n===== SIMULATION CALIBRATION SUMMARY =====\n")

print(summary_table, row.names = FALSE)

cat("\n===== CALIBRATION FILES =====\n")

cat("S1:", s1_path, "\n")
cat("S2:", s2_path, "\n")

cat("\nTables:", table_dir, "\n")
cat("Figures:", figure_dir, "\n")

cat("\n===== SCRIPT 22 COMPLETED =====\n")
