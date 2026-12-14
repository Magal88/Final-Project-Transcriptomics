#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 19_batch_effect_diagnostics.R
# === BINF-6430 ACADEMIC HEADER END ===

# ============================================================
# Batch-effect and statistical precision diagnostics
# Reviewer Revision V2
# ============================================================

options(stringsAsFactors = FALSE)

set.seed(6430)

.libPaths(unique(c(
  path.expand("~/R/binf6430-library"),
  path.expand("~/R/srebf2-library"),
  .libPaths()
)))

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(ggplot2)
})

alpha <- 0.05

table_dir <- "tables/reviewer_validation/batch_diagnostics"
figure_dir <- "figures/reviewer_validation/batch_diagnostics"

dir.create(
  table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 1. Load and validate input data
# ============================================================

input_file <- "data/processed/bottomly_filtered.rds"

stopifnot(file.exists(input_file))

obj <- readRDS(input_file)

counts <- as.matrix(obj$counts)
metadata <- as.data.frame(obj$pheno)

stopifnot(
  identical(colnames(counts), rownames(metadata)),
  nrow(counts) == 11870L,
  ncol(counts) == 21L,
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts)),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == round(counts)),
  all(rowSums(counts) >= 10),
  all(colSums(counts) > 0)
)

metadata$strain <- factor(
  metadata$strain,
  levels = c("C57BL/6J", "DBA/2J"),
  labels = c("B6", "D2")
)

metadata$batch <- factor(
  metadata$experiment.number
)

stopifnot(
  !anyNA(metadata$strain),
  !anyNA(metadata$batch),
  nlevels(metadata$strain) == 2L,
  nlevels(metadata$batch) == 3L
)

cat("\n===== INPUT DATA =====\n")
cat("Genes:", nrow(counts), "\n")
cat("Samples:", ncol(counts), "\n")

print(table(metadata$strain, metadata$batch))

# ============================================================
# 2. Construct experimental designs
# ============================================================

design_u <- model.matrix(
  ~ strain,
  data = metadata
)

design_a <- model.matrix(
  ~ batch + strain,
  data = metadata
)

stopifnot(
  qr(design_u)$rank == ncol(design_u),
  qr(design_a)$rank == ncol(design_a),
  "strainD2" %in% colnames(design_u),
  "strainD2" %in% colnames(design_a)
)

design_summary <- data.frame(
  model = c("Unadjusted", "Adjusted"),
  samples = nrow(metadata),
  coefficients = c(
    ncol(design_u),
    ncol(design_a)
  ),
  rank = c(
    qr(design_u)$rank,
    qr(design_a)$rank
  ),
  residual_df = c(
    nrow(metadata) - qr(design_u)$rank,
    nrow(metadata) - qr(design_a)$rank
  )
)

write.csv(
  design_summary,
  file.path(table_dir, "design_summary.csv"),
  row.names = FALSE
)

print(design_summary, row.names = FALSE)

# ============================================================
# 3. TMM normalization
# ============================================================

cat("\n===== TMM NORMALIZATION =====\n")

y <- DGEList(counts = counts)

if ("normLibSizes" %in% getNamespaceExports("edgeR")) {

  y <- edgeR::normLibSizes(
    y,
    method = "TMM"
  )

} else {

  y <- edgeR::calcNormFactors(
    y,
    method = "TMM"
  )

}

logCPM <- edgeR::cpm(
  y,
  log = TRUE,
  prior.count = 2
)

stopifnot(all(is.finite(logCPM)))

normalization_summary <- data.frame(
  sample = colnames(counts),
  strain = metadata$strain,
  batch = metadata$batch,
  library_size = y$samples$lib.size,
  TMM_factor = y$samples$norm.factors,
  effective_library_size =
    y$samples$lib.size *
    y$samples$norm.factors
)

write.csv(
  normalization_summary,
  file.path(table_dir, "normalization_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 4. Exploratory batch removal
# ============================================================

# Preserve strain-associated expression differences.
# Corrected expression is used ONLY for visualization.
# It is not used as input to differential expression.

logCPM_corrected <- limma::removeBatchEffect(
  logCPM,
  batch = metadata$batch,
  design = design_u
)

stopifnot(
  all(is.finite(logCPM_corrected))
)

# ============================================================
# 5. Principal component analysis
# ============================================================

cat("\n===== PCA ANALYSIS =====\n")

pca_before <- prcomp(
  t(logCPM),
  center = TRUE,
  scale. = FALSE
)

pca_after <- prcomp(
  t(logCPM_corrected),
  center = TRUE,
  scale. = FALSE
)

make_pca_table <- function(pca, label) {

  variance <- 100 * pca$sdev^2 /
    sum(pca$sdev^2)

  data.frame(
    sample = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    strain = metadata$strain,
    batch = metadata$batch,
    PC1_variance = variance[1],
    PC2_variance = variance[2],
    condition = label
  )
}

pca_table_before <- make_pca_table(
  pca_before,
  "Before batch removal"
)

pca_table_after <- make_pca_table(
  pca_after,
  "After batch removal"
)

pca_table <- rbind(
  pca_table_before,
  pca_table_after
)

write.csv(
  pca_table,
  file.path(table_dir, "PCA_coordinates.csv"),
  row.names = FALSE
)

pca_variance <- rbind(

  data.frame(
    condition = "Before",
    PC = seq_along(pca_before$sdev),
    variance_percent =
      100 * pca_before$sdev^2 /
      sum(pca_before$sdev^2)
  ),

  data.frame(
    condition = "After",
    PC = seq_along(pca_after$sdev),
    variance_percent =
      100 * pca_after$sdev^2 /
      sum(pca_after$sdev^2)
  )
)

write.csv(
  pca_variance,
  file.path(table_dir, "PCA_variance_explained.csv"),
  row.names = FALSE
)

# ============================================================
# 6. Publication-quality plotting functions
# ============================================================

theme_set(
  theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      legend.position = "right"
    )
)

save_figure <- function(
    p,
    filename,
    width = 8,
    height = 6
) {

  ggsave(
    filename = file.path(
      figure_dir,
      paste0(filename, ".png")
    ),
    plot = p,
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
    plot = p,
    width = width,
    height = height
  )
}

make_pca_plot <- function(d, plot_title) {

  ggplot(
    d,
    aes(
      x = PC1,
      y = PC2,
      color = strain,
      shape = batch
    )
  ) +

    geom_point(size = 4) +

    scale_color_manual(
      values = c(
        B6 = "#4477AA",
        D2 = "#CC6677"
      ),
      labels = c(
        B6 = "C57BL/6J",
        D2 = "DBA/2J"
      )
    ) +

    labs(
      title = plot_title,
      x = sprintf(
        "PC1 (%.1f%%)",
        d$PC1_variance[1]
      ),
      y = sprintf(
        "PC2 (%.1f%%)",
        d$PC2_variance[1]
      ),
      color = "Mouse strain",
      shape = "Sequencing batch"
    )
}

save_figure(
  make_pca_plot(
    pca_table_before,
    "PCA before exploratory batch removal"
  ),
  "Figure_01_PCA_before"
)

save_figure(
  make_pca_plot(
    pca_table_after,
    "PCA after exploratory batch removal"
  ),
  "Figure_02_PCA_after"
)

# ============================================================
# 7. Nested linear models and partial batch R-squared
# ============================================================

cat("\n===== RESIDUAL VARIANCE DIAGNOSTICS =====\n")

fit_u <- lmFit(logCPM, design_u)

fit_a <- lmFit(logCPM, design_a)

rss_u <- fit_u$sigma^2 *
  fit_u$df.residual

rss_a <- fit_a$sigma^2 *
  fit_a$df.residual

partial_r2_batch <- ifelse(
  rss_u > 0,
  (rss_u - rss_a) / rss_u,
  NA_real_
)

# Bound minor numerical rounding errors.

partial_r2_batch <- pmax(
  0,
  pmin(1, partial_r2_batch)
)

variance_table <- data.frame(
  gene = rownames(counts),
  residual_variance_unadjusted = fit_u$sigma^2,
  residual_variance_adjusted = fit_a$sigma^2,
  RSS_unadjusted = rss_u,
  RSS_adjusted = rss_a,
  partial_R2_batch = partial_r2_batch
)

variance_table$variance_ratio <- with(
  variance_table,
  ifelse(
    residual_variance_unadjusted > 0,
    residual_variance_adjusted /
      residual_variance_unadjusted,
    NA_real_
  )
)

write.csv(
  variance_table,
  file.path(table_dir, "gene_variance_diagnostics.csv"),
  row.names = FALSE
)

# ============================================================
# 8. Exploratory partial F-test for batch association
# ============================================================

df_num <- qr(design_a)$rank -
  qr(design_u)$rank

df_den <- nrow(metadata) -
  qr(design_a)$rank

valid <- is.finite(rss_u) &
  is.finite(rss_a) &
  rss_a > 0

batch_F <- rep(
  NA_real_,
  nrow(counts)
)

batch_F[valid] <- pmax(
  0,
  (
    (rss_u[valid] - rss_a[valid]) / df_num
  ) /
    (rss_a[valid] / df_den)
)

batch_p <- pf(
  batch_F,
  df1 = df_num,
  df2 = df_den,
  lower.tail = FALSE
)

batch_test <- data.frame(
  gene = rownames(counts),
  F_statistic = batch_F,
  pvalue = batch_p,
  padj = p.adjust(batch_p, method = "BH"),
  partial_R2_batch = partial_r2_batch
)

write.csv(
  batch_test,
  file.path(table_dir, "exploratory_batch_association.csv"),
  row.names = FALSE
)

# ============================================================
# 9. Limma-voom statistical precision analysis
# ============================================================

cat("\n===== VOOM STANDARD-ERROR ANALYSIS =====\n")

# Classical voom is retained for comparability with Script 18.

v_u <- voom(
  y,
  design_u,
  plot = FALSE
)

v_a <- voom(
  y,
  design_a,
  plot = FALSE
)

fit_voom_u <- eBayes(
  lmFit(v_u, design_u)
)

fit_voom_a <- eBayes(
  lmFit(v_a, design_a)
)

coef_u <- match(
  "strainD2",
  colnames(design_u)
)

coef_a <- match(
  "strainD2",
  colnames(design_a)
)

stopifnot(
  !is.na(coef_u),
  !is.na(coef_a)
)

# Moderated standard errors:
# SE = unscaled coefficient SE * sqrt(posterior variance)

se_u <- fit_voom_u$stdev.unscaled[, coef_u] *
  sqrt(fit_voom_u$s2.post)

se_a <- fit_voom_a$stdev.unscaled[, coef_a] *
  sqrt(fit_voom_a$s2.post)

p_u <- fit_voom_u$p.value[, coef_u]

p_a <- fit_voom_a$p.value[, coef_a]

se_table <- data.frame(
  gene = rownames(counts),
  log2FC_unadjusted =
    fit_voom_u$coefficients[, coef_u],
  log2FC_adjusted =
    fit_voom_a$coefficients[, coef_a],
  SE_unadjusted = se_u,
  SE_adjusted = se_a,
  pvalue_unadjusted = p_u,
  pvalue_adjusted = p_a,
  padj_unadjusted = p.adjust(p_u, method = "BH"),
  padj_adjusted = p.adjust(p_a, method = "BH")
)

se_table$SE_ratio <- ifelse(
  se_u > 0,
  se_a / se_u,
  NA_real_
)

se_table$SE_percent_change <- 100 *
  (se_table$SE_ratio - 1)

se_table$absolute_log2FC_change <- abs(
  se_table$log2FC_adjusted -
    se_table$log2FC_unadjusted
)

# ============================================================
# 10. Significance transitions
# ============================================================

se_table$transition <- with(

  se_table,

  ifelse(
    !is.finite(padj_unadjusted) |
      !is.finite(padj_adjusted),

    "Unavailable",

    ifelse(
      padj_unadjusted <= alpha &
        padj_adjusted <= alpha,

      "Shared significant",

      ifelse(
        padj_unadjusted > alpha &
          padj_adjusted <= alpha,

        "Gained significance",

        ifelse(
          padj_unadjusted <= alpha &
            padj_adjusted > alpha,

          "Lost significance",

          "Not significant"
        )
      )
    )
  )
)

write.csv(
  se_table,
  file.path(table_dir, "voom_standard_error_comparison.csv"),
  row.names = FALSE
)

# ============================================================
# 11. Cross-check against Script 18
# ============================================================

cat("\n===== SCRIPT 18 CONSISTENCY CHECK =====\n")

previous_file <- paste0(
  "tables/reviewer_validation/batch_DE/",
  "DE_discovery_summary.csv"
)

current_counts <- c(
  sum(se_table$padj_unadjusted <= alpha, na.rm = TRUE),
  sum(se_table$padj_adjusted <= alpha, na.rm = TRUE)
)

consistency <- data.frame(
  model = c("Unadjusted", "Adjusted"),
  script19_discoveries = current_counts,
  script18_discoveries = NA_integer_,
  exact_match = NA
)

if (file.exists(previous_file)) {

  previous <- read.csv(previous_file)

  previous <- subset(
    previous,
    method == "limma_voom"
  )

  consistency$script18_discoveries <-
    previous$significant[
      match(consistency$model, previous$model)
    ]

  consistency$exact_match <-
    consistency$script19_discoveries ==
    consistency$script18_discoveries

  if (!all(consistency$exact_match %in% TRUE)) {

    warning(
      "Script 18 and Script 19 discovery counts differ."
    )

  }

} else {

  warning("Script 18 summary not found.")

}

write.csv(
  consistency,
  file.path(table_dir, "script18_consistency_check.csv"),
  row.names = FALSE
)

print(consistency, row.names = FALSE)

# ============================================================
# 12. Generate variance diagnostic figures
# ============================================================

cat("\n===== GENERATING FIGURES =====\n")

p3 <- ggplot(
  variance_table,
  aes(x = partial_R2_batch)
) +

  geom_histogram(
    bins = 50,
    fill = "#4477AA",
    color = "white",
    na.rm = TRUE
  ) +

  geom_vline(
    xintercept = median(
      partial_r2_batch,
      na.rm = TRUE
    ),
    color = "#CC6677",
    linetype = "dashed"
  ) +

  labs(
    title = "Batch-associated expression variability",
    x = "Partial R-squared for sequencing batch",
    y = "Number of genes"
  )

save_figure(
  p3,
  "Figure_03_partial_batch_R2"
)

# ------------------------------------------------------------
# Residual variance comparison
# ------------------------------------------------------------

p4 <- ggplot(

  subset(
    variance_table,
    is.finite(residual_variance_unadjusted) &
      is.finite(residual_variance_adjusted) &
      residual_variance_unadjusted > 0 &
      residual_variance_adjusted > 0
  ),

  aes(
    x = residual_variance_unadjusted,
    y = residual_variance_adjusted
  )

) +

  geom_point(
    alpha = 0.15,
    size = 0.6,
    color = "#4477AA"
  ) +

  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "#CC6677"
  ) +

  scale_x_log10() +
  scale_y_log10() +

  coord_equal() +

  labs(
    title = "Residual variance before and after adjustment",
    x = "Unadjusted residual variance",
    y = "Batch-adjusted residual variance"
  )

save_figure(
  p4,
  "Figure_04_residual_variance"
)

# ------------------------------------------------------------
# Moderated standard-error comparison
# ------------------------------------------------------------

p5 <- ggplot(

  subset(
    se_table,
    is.finite(SE_unadjusted) &
      is.finite(SE_adjusted) &
      SE_unadjusted > 0 &
      SE_adjusted > 0
  ),

  aes(
    x = SE_unadjusted,
    y = SE_adjusted
  )

) +

  geom_point(
    alpha = 0.15,
    size = 0.6,
    color = "#228833"
  ) +

  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "#CC6677"
  ) +

  scale_x_log10() +
  scale_y_log10() +

  coord_equal() +

  labs(
    title = "Moderated standard-error comparison",
    x = "Unadjusted standard error",
    y = "Batch-adjusted standard error"
  )

save_figure(
  p5,
  "Figure_05_standard_errors"
)

# ------------------------------------------------------------
# Precision by significance transition
# ------------------------------------------------------------

p6 <- ggplot(

  subset(
    se_table,
    is.finite(SE_ratio) &
      SE_ratio > 0
  ),

  aes(
    x = transition,
    y = log2(SE_ratio),
    fill = transition
  )

) +

  geom_boxplot(
    outlier.alpha = 0.15,
    na.rm = TRUE
  ) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +

  coord_flip() +

  guides(fill = "none") +

  labs(
    title = "Statistical precision by significance transition",
    x = NULL,
    y = "log2(adjusted SE / unadjusted SE)"
  )

save_figure(
  p6,
  "Figure_06_precision_by_significance_transition",
  width = 9,
  height = 6
)

# ------------------------------------------------------------
# Relationship between batch R2 and SE change
# ------------------------------------------------------------

combined <- merge(
  variance_table,
  se_table,
  by = "gene",
  sort = FALSE
)

p7 <- ggplot(

  subset(
    combined,
    is.finite(partial_R2_batch) &
      is.finite(SE_ratio) &
      SE_ratio > 0
  ),

  aes(
    x = partial_R2_batch,
    y = log2(SE_ratio)
  )

) +

  geom_point(
    alpha = 0.12,
    size = 0.6,
    color = "#4477AA"
  ) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "#CC6677"
  ) +

  geom_smooth(
    method = "loess",
    formula = y ~ x,
    se = FALSE,
    color = "#228833"
  ) +

  labs(
    title = "Batch-associated variability and precision",
    x = "Partial batch R-squared",
    y = "log2(adjusted SE / unadjusted SE)"
  )

save_figure(
  p7,
  "Figure_07_batch_R2_vs_precision"
)

# ============================================================
# 13. Diagnostic summary
# ============================================================

summary_table <- data.frame(

  metric = c(
    "Input genes",
    "Biological samples",
    "Sequencing batches",
    "Median partial batch R2",
    "Genes with exploratory batch FDR <= 0.05",
    "Median adjusted/unadjusted residual variance",
    "Percent genes with reduced residual variance",
    "Median adjusted/unadjusted voom SE",
    "Percent genes with reduced voom SE",
    "Median percent change in voom SE",
    "Unadjusted voom discoveries",
    "Adjusted voom discoveries",
    "Pearson log2FC correlation",
    "Spearman log2FC correlation"
  ),

  value = c(
    nrow(counts),
    ncol(counts),
    nlevels(metadata$batch),

    median(
      partial_r2_batch,
      na.rm = TRUE
    ),

    sum(
      batch_test$padj <= alpha,
      na.rm = TRUE
    ),

    median(
      variance_table$variance_ratio,
      na.rm = TRUE
    ),

    100 * mean(
      variance_table$variance_ratio < 1,
      na.rm = TRUE
    ),

    median(
      se_table$SE_ratio,
      na.rm = TRUE
    ),

    100 * mean(
      se_table$SE_ratio < 1,
      na.rm = TRUE
    ),

    median(
      se_table$SE_percent_change,
      na.rm = TRUE
    ),

    current_counts[1],
    current_counts[2],

    cor(
      se_table$log2FC_unadjusted,
      se_table$log2FC_adjusted,
      method = "pearson",
      use = "complete.obs"
    ),

    cor(
      se_table$log2FC_unadjusted,
      se_table$log2FC_adjusted,
      method = "spearman",
      use = "complete.obs"
    )
  )
)

write.csv(
  summary_table,
  file.path(table_dir, "batch_diagnostics_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 14. Precision by significance transition
# ============================================================

transition_summary <- do.call(

  rbind,

  lapply(

    split(
      se_table,
      se_table$transition
    ),

    function(d) {

      data.frame(
        transition = d$transition[1],
        genes = nrow(d),

        median_SE_ratio = median(
          d$SE_ratio,
          na.rm = TRUE
        ),

        median_SE_percent_change = median(
          d$SE_percent_change,
          na.rm = TRUE
        ),

        percent_with_reduced_SE = 100 * mean(
          d$SE_ratio < 1,
          na.rm = TRUE
        ),

        median_absolute_log2FC_change = median(
          d$absolute_log2FC_change,
          na.rm = TRUE
        )
      )
    }
  )
)

stopifnot(
  sum(transition_summary$genes) == nrow(counts)
)

write.csv(
  transition_summary,
  file.path(table_dir, "precision_transition_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 15. Reproducibility and provenance
# ============================================================

packages <- c(
  "edgeR",
  "limma",
  "ggplot2"
)

package_versions <- data.frame(
  package = packages,
  version = vapply(
    packages,
    function(p) as.character(packageVersion(p)),
    character(1)
  )
)

write.csv(
  package_versions,
  file.path(table_dir, "package_versions.csv"),
  row.names = FALSE
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(table_dir, "sessionInfo.txt")
)

write.csv(
  data.frame(
    input = input_file,
    md5 = unname(tools::md5sum(input_file))
  ),
  file.path(table_dir, "input_checksum.csv"),
  row.names = FALSE
)

writeLines(

  c(
    "Authors: Magali Eisik and Md Tariqul Islam",
    "Northeastern University",
    "Bioinformatics Department",
    "Project header date: Dec 13, 2026",
    "Seed: 6430",
    "BH-adjusted significance threshold: 0.05",
    "Normalization: TMM",
    "LogCPM prior count: 2",
    "Unadjusted model: ~ strain",
    "Adjusted model: ~ batch + strain",
    "Contrast: DBA/2J versus C57BL/6J",
    "Batch removal used only for exploratory PCA.",
    "Differential expression uses original counts.",
    "PCA axes estimated separately before and after removal.",
    "Partial R2 uses nested unweighted logCPM models.",
    "Partial F-tests are exploratory batch association tests.",
    "Voom weights re-estimated separately for each design.",
    "Standard errors use moderated posterior variances.",
    "Reduced standard errors do not establish biological accuracy.",
    "No comprehensive gene-level ground truth is available."
  ),

  file.path(table_dir, "diagnostic_parameters.txt")
)

# ============================================================
# 16. Final execution summary
# ============================================================

cat("\n===== BATCH DIAGNOSTICS SUMMARY =====\n")

print(
  summary_table,
  row.names = FALSE
)

cat("\n===== PRECISION TRANSITION SUMMARY =====\n")

print(
  transition_summary,
  row.names = FALSE
)

cat("\n===== PCA VARIANCE EXPLAINED =====\n")

print(
  subset(pca_variance, PC <= 5),
  row.names = FALSE
)

cat("\n===== SCRIPT 18 CONSISTENCY CHECK =====\n")

print(
  consistency,
  row.names = FALSE
)

cat("\n===== BATCH DIAGNOSTICS COMPLETED =====\n")

cat("Tables:", table_dir, "\n")
cat("Figures:", figure_dir, "\n")
