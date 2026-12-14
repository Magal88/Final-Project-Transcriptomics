#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 26_simulation_realism_diagnostics.R
# === BINF-6430 ACADEMIC HEADER END ===

options(stringsAsFactors = FALSE, warn = 1)

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

# ============================================================
# 1. Configuration
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "pilot"

stopifnot(mode %in% c("pilot", "production"))

root <- "data/processed/reviewer_validation/simulation_v2"

manifest_path <- file.path(
  "tables/reviewer_validation/simulation_generation",
  mode, "simulation_manifest.csv"
)

metrics_path <- file.path(
  "tables/reviewer_validation/simulation_benchmark",
  mode, "replicate_metrics.csv"
)

checkpoint_dir <- file.path(
  root, mode, "benchmark_results"
)

reference_path <- file.path(
  root, "calibration", "S2_empirical_calibration.rds"
)

table_dir <- file.path(
  "tables/reviewer_validation/simulation_realism", mode
)

figure_dir <- file.path(
  "figures/reviewer_validation/simulation_realism", mode
)

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

methods <- c(
  "DESeq2",
  "edgeR_GLM_LRT",
  "edgeR_QL",
  "limma_voom"
)

method_colors <- c(
  DESeq2 = "#AA3377",
  edgeR_GLM_LRT = "#CC6677",
  edgeR_QL = "#4477AA",
  limma_voom = "#228833"
)

sim_colors <- c(
  S1 = "#4477AA",
  S2 = "#228833"
)

alpha <- 0.05
thresholds <- c(0.05, 0.10, 0.25, 0.50, 0.75)
expected <- if (mode == "production") 750L else 75L

cat("====================================================\n")
cat("BINF-6430 SIMULATION REALISM DIAGNOSTICS\n")
cat("Mode:", mode, "\n")
cat("Expected datasets:", expected, "\n")
cat("No differential expression model refitting\n")
cat("====================================================\n")

# ============================================================
# 2. Input validation
# ============================================================

stopifnot(
  file.exists(manifest_path),
  file.exists(metrics_path),
  file.exists(reference_path)
)

manifest <- read.csv(manifest_path)
metrics <- read.csv(metrics_path)
reference <- readRDS(reference_path)

stopifnot(
  nrow(manifest) == expected,
  !anyDuplicated(manifest$dataset),
  all(manifest$status %in% c(
    "generated", "checkpoint_reused"
  )),
  nrow(metrics) == expected * length(methods),
  !anyDuplicated(metrics[, c("dataset", "method")]),
  setequal(metrics$dataset, manifest$dataset),
  setequal(metrics$method, methods),
  all(metrics$status == "success"),
  all(metrics$cutoff == alpha),
  all(is.finite(metrics$FDP)),
  all(metrics$FDP >= 0 & metrics$FDP <= 1),
  all(table(metrics$dataset) == length(methods)),
  all(file.exists(manifest$file)),
  identical(
    colnames(reference$counts),
    rownames(reference$pheno)
  )
)

# ============================================================
# 3. Utility functions
# ============================================================

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) median(x) else NA_real_
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

safe_cor <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)

  if (sum(keep) < 3L) return(NA_real_)

  x <- x[keep]
  y <- y[keep]

  if (sd(x) == 0 || sd(y) == 0) return(NA_real_)

  cor(x, y, method = "spearman")
}

normalize_tmm <- function(counts) {
  y <- DGEList(counts = counts)

  if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
    y <- edgeR::normLibSizes(y, method = "TMM")
  } else {
    y <- edgeR::calcNormFactors(y, method = "TMM")
  }

  y
}

write_table <- function(x, name) {
  write.csv(
    x,
    file.path(table_dir, name),
    row.names = FALSE,
    na = ""
  )
}

save_plot <- function(p, name, width = 12, height = 7) {

  ggsave(
    file.path(figure_dir, paste0(name, ".png")),
    p, width = width, height = height,
    dpi = 300, bg = "white"
  )

  ggsave(
    file.path(figure_dir, paste0(name, ".pdf")),
    p, width = width, height = height,
    bg = "white"
  )
}

plot_theme <- theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey94")
  )

# ============================================================
# 4. Correlation diagnostics
# ============================================================

# Restrict analysis to non-injected genes.
# Residualization removes fitted group means.
# A degrees-of-freedom-specific null reference is reported
# because absolute correlations depend on sample size.

correlation_diagnostics <- function(
    log_expression, group, seed, max_genes = 500L) {

  set.seed(seed)

  variable <- apply(log_expression, 1, sd) > 1e-10
  z <- log_expression[variable, , drop = FALSE]

  if (nrow(z) < 2L) {
    stop("Insufficient variable genes for correlation")
  }

  selected <- sample.int(
    nrow(z), min(max_genes, nrow(z))
  )

  z <- z[selected, , drop = FALSE]

  design <- model.matrix(~ factor(group))
  residuals <- t(qr.resid(qr(design), t(z)))

  residual_df <- ncol(z) - qr(design)$rank

  correlation_summary <- function(mat) {

    keep <- apply(mat, 1, sd) > 1e-10
    mat <- mat[keep, , drop = FALSE]

    if (nrow(mat) < 2L) {
      return(c(mean_abs = NA_real_, strong = NA_real_))
    }

    r <- cor(t(mat))
    values <- r[upper.tri(r)]
    values <- values[is.finite(values)]

    c(
      mean_abs = safe_mean(abs(values)),
      strong = safe_mean(abs(values) > 0.5)
    )
  }

  raw <- correlation_summary(z)
  residual <- correlation_summary(residuals)

  # Expected absolute cosine for independent isotropic
  # Gaussian vectors in a residual space of dimension d.
  # This is an illustrative null reference, not a formal
  # RNA-seq correlation significance test.

  expected_abs <- if (residual_df > 1L) {
    exp(
      lgamma(residual_df / 2) -
      0.5 * log(pi) -
      lgamma((residual_df + 1) / 2)
    )
  } else {
    NA_real_
  }

  data.frame(
    correlation_genes = nrow(z),
    residual_df = residual_df,
    raw_mean_abs_correlation = unname(raw["mean_abs"]),
    residual_mean_abs_correlation =
      unname(residual["mean_abs"]),
    residual_fraction_abs_r_gt_05 =
      unname(residual["strong"]),
    gaussian_null_expected_abs_r = expected_abs,
    residual_correlation_excess =
      unname(residual["mean_abs"]) - expected_abs
  )
}

# ============================================================
# 5. Baseline imbalance diagnostics
# ============================================================

group_difference <- function(z, group) {
  rowMeans(z[, group == "Treatment", drop = FALSE]) -
    rowMeans(z[, group == "Control", drop = FALSE])
}

baseline_diagnostics <- function(x, retained) {

  group <- as.character(x$pheno$group)

  empty <- data.frame(
    batch_total_variation = NA_real_,
    batch_design_full_rank = NA,
    baseline_median_abs_log2FC = NA_real_,
    baseline_fraction_abs_log2FC_gt_1 = NA_real_,
    baseline_PC1_standardized_difference = NA_real_,
    baseline_PC2_standardized_difference = NA_real_,
    baseline_library_log2_ratio = NA_real_
  )

  if (x$metadata$simulator != "S2") return(empty)

  source_ids <- as.character(x$pheno$source_sample)

  stopifnot(
    !anyNA(source_ids),
    !anyDuplicated(source_ids),
    all(source_ids %in% colnames(reference$counts))
  )

  genes <- x$truth$gene[retained & !x$truth$is_de]

  stopifnot(all(genes %in% rownames(reference$counts)))

  baseline <- reference$counts[
    genes, source_ids, drop = FALSE
  ]

  y <- normalize_tmm(baseline)
  z <- cpm(y, log = TRUE, prior.count = 2)

  delta <- group_difference(z, group)

  batch <- factor(x$pheno$batch)

  tab <- table(batch, factor(
    group, levels = c("Control", "Treatment")
  ))

  proportions <- prop.table(tab, margin = 2)

  batch_tv <- sum(
    abs(proportions[, 1] - proportions[, 2])
  ) / 2

  design <- if (nlevels(batch) > 1L) {
    model.matrix(~ batch + factor(group))
  } else {
    model.matrix(~ factor(group))
  }

  pc <- prcomp(t(z), center = TRUE, scale. = FALSE)

  pc_difference <- function(k) {

    if (ncol(pc$x) < k) return(NA_real_)

    v <- pc$x[, k]

    if (sd(v) < 1e-10) return(NA_real_)

    abs(
      mean(v[group == "Treatment"]) -
        mean(v[group == "Control"])
    ) / sd(v)
  }

  lib <- colSums(reference$counts[
    , source_ids, drop = FALSE
  ])

  data.frame(
    batch_total_variation = batch_tv,
    batch_design_full_rank =
      qr(design)$rank == ncol(design),
    baseline_median_abs_log2FC = median(abs(delta)),
    baseline_fraction_abs_log2FC_gt_1 =
      mean(abs(delta) > 1),
    baseline_PC1_standardized_difference =
      pc_difference(1),
    baseline_PC2_standardized_difference =
      pc_difference(2),
    baseline_library_log2_ratio =
      mean(log2(lib[group == "Treatment"])) -
      mean(log2(lib[group == "Control"]))
  )
}

# ============================================================
# 6. Process one dataset and its benchmark checkpoint
# ============================================================

audit_dataset <- function(i) {

  spec <- manifest[i, , drop = FALSE]

  path <- file.path(
    checkpoint_dir,
    paste0(spec$dataset, "_benchmark.rds")
  )

  stopifnot(
    file.exists(path),
    identical(
      unname(tools::md5sum(spec$file)),
      as.character(spec$md5)
    )
  )

  x <- readRDS(spec$file)
  checkpoint <- readRDS(path)

  stopifnot(
    identical(x$metadata$dataset, spec$dataset),
    identical(checkpoint$dataset, spec$dataset),
    identical(
      checkpoint$input_md5,
      as.character(spec$md5)
    ),
    identical(rownames(x$counts), x$truth$gene),
    identical(colnames(x$counts), rownames(x$pheno)),
    all(is.finite(x$counts)),
    all(x$counts >= 0),
    all(x$counts == floor(x$counts)),
    setequal(names(checkpoint$gene_results), methods),
    all(checkpoint$metrics$status == "success"),
    isTRUE(all.equal(checkpoint$alpha, alpha))
  )

  retained <- rowSums(x$counts) >= 10

  counts <- x$counts[retained, , drop = FALSE]

  group <- as.character(x$pheno$group)
  truth <- x$truth
  is_de <- truth$is_de

  stopifnot(
    all(table(group) == spec$n),
    !anyNA(is_de),
    sum(is_de) > 0,
    sum(retained & is_de) > 0
  )

  y <- normalize_tmm(counts)

  log_expression <- cpm(
    y, log = TRUE, prior.count = 2
  )

  null_genes <- !is_de[retained]

  # Mean-variance diagnostics use non-injected genes.

  null_counts <- counts[null_genes, , drop = FALSE]

  mu <- rowMeans(null_counts)
  variance <- apply(null_counts, 1, var)

  fano <- variance / pmax(mu, 1e-10)

  lfc <- abs(truth$true_log2FC[is_de])

  lib <- colSums(x$counts)

  corr <- correlation_diagnostics(
    log_expression[null_genes, , drop = FALSE],
    group,
    seed = spec$seed
  )

  baseline <- baseline_diagnostics(x, retained)

  current <- metrics[
    metrics$dataset == spec$dataset, ,
    drop = FALSE
  ]

  current <- current[
    match(methods, current$method), ,
    drop = FALSE
  ]

  checkpoint_metrics <- checkpoint$metrics[
    match(methods, checkpoint$metrics$method), ,
    drop = FALSE
  ]

  stopifnot(
    isTRUE(all.equal(
      current$FDP, checkpoint_metrics$FDP,
      tolerance = 1e-10
    ))
  )

  # Independently recompute discoveries from gene-level
  # results and audit agreement with Script 24.

  false_positive_sets <- setNames(
    vector("list", length(methods)), methods
  )

  for (m in methods) {

    res <- checkpoint$gene_results[[m]]

    stopifnot(
      !anyDuplicated(res$gene),
      setequal(res$gene, truth$gene[retained])
    )

    idx <- match(res$gene, truth$gene)

    called <- is.finite(res$padj) &
      res$padj <= alpha

    fp <- sum(called & !is_de[idx])
    tp <- sum(called & is_de[idx])

    old <- current[current$method == m, ]

    stopifnot(
      fp == old$FP,
      tp == old$TP,
      sum(called) == old$calls,
      abs(fp / max(fp + tp, 1) - old$FDP) < 1e-10
    )

    false_positive_sets[[m]] <-
      res$gene[called & !is_de[idx]]
  }

  pairs <- combn(methods, 2, simplify = FALSE)

  fp_overlap <- do.call(rbind, lapply(pairs, function(p) {

    a <- false_positive_sets[[p[1]]]
    b <- false_positive_sets[[p[2]]]

    u <- length(union(a, b))
    shared <- length(intersect(a, b))

    data.frame(
      dataset = spec$dataset,
      simulator = spec$simulator,
      n = spec$n,
      prop_de = spec$prop_de,
      method1 = p[1],
      method2 = p[2],
      shared_false_positives = shared,
      union_false_positives = u,
      false_positive_jaccard =
        if (u > 0) shared / u else NA_real_
    )
  }))

  diagnostics <- cbind(
    spec[, c(
      "dataset", "simulator", "n",
      "prop_de", "replicate", "seed"
    )],
    data.frame(
      genes_generated = nrow(x$counts),
      genes_retained = sum(retained),
      zero_fraction_generated = mean(x$counts == 0),
      zero_fraction_retained = mean(counts == 0),
      median_library_size = median(lib),
      library_size_CV = sd(lib) / mean(lib),
      library_log2_group_ratio =
        mean(log2(lib[group == "Treatment"])) -
        mean(log2(lib[group == "Control"])),
      TMM_factor_range =
        diff(range(y$samples$norm.factors)),
      median_null_gene_mean = median(mu),
      median_null_gene_variance = median(variance),
      median_null_gene_fano = median(fano),
      mean_variance_spearman = safe_cor(mu, variance),
      median_abs_injected_log2FC = median(lfc),
      mean_abs_injected_log2FC = mean(lfc),
      fraction_injected_abs_log2FC_lt_05 =
        mean(lfc < 0.5),
      fraction_injected_abs_log2FC_ge_1 =
        mean(lfc >= 1),
      filtering_loss =
        sum(is_de & !retained) / sum(is_de),
      mean_FDP_across_methods = mean(current$FDP),
      maximum_FDP = max(current$FDP),
      methods_FDP_gt_005 = sum(current$FDP > 0.05),
      methods_FDP_gt_025 = sum(current$FDP > 0.25),
      methods_FDP_gt_050 = sum(current$FDP > 0.50),
      methods_FDP_gt_075 = sum(current$FDP > 0.75)
    ),
    corr,
    baseline
  )

  sample_audit <- data.frame(
    dataset = spec$dataset,
    simulator = spec$simulator,
    n = spec$n,
    prop_de = spec$prop_de,
    sample = colnames(x$counts),
    group = group,
    source_sample = x$pheno$source_sample,
    batch = x$pheno$batch,
    library_size = lib,
    TMM_factor = y$samples$norm.factors,
    maximum_FDP = max(current$FDP)
  )

  list(
    diagnostics = diagnostics,
    samples = sample_audit,
    overlap = fp_overlap
  )
}

# ============================================================
# 7. Sequential execution
# ============================================================

records <- vector("list", nrow(manifest))

for (i in seq_len(nrow(manifest))) {

  records[[i]] <- audit_dataset(i)

  if (i %% 25L == 0L || i == nrow(manifest)) {
    cat(
      "Audited:", i, "/", nrow(manifest),
      "datasets\n"
    )
  }
}

diagnostics <- bind_rows(
  lapply(records, `[[`, "diagnostics")
)

samples <- bind_rows(
  lapply(records, `[[`, "samples")
)

overlap <- bind_rows(
  lapply(records, `[[`, "overlap")
)

stopifnot(
  nrow(diagnostics) == expected,
  nrow(overlap) == expected * 6L,
  !anyDuplicated(diagnostics$dataset)
)

write_table(
  diagnostics, "dataset_realism_diagnostics.csv"
)

write_table(
  samples, "sample_composition_audit.csv"
)

write_table(
  overlap, "false_positive_gene_overlap.csv"
)

# ============================================================
# 8. Scenario-level FDP exceedance
# ============================================================

exceedance <- bind_rows(lapply(thresholds, function(t) {

  metrics %>%
    group_by(simulator, n, prop_de, method) %>%
    summarise(
      threshold = t,
      replicates = n(),
      exceedances = sum(FDP > t),
      exceedance_rate = mean(FDP > t),
      .groups = "drop"
    )
}))

# Wilson intervals for descriptive exceedance probabilities.

z <- qnorm(0.975)
p <- exceedance$exceedance_rate
N <- exceedance$replicates

center <- (p + z^2 / (2 * N)) / (1 + z^2 / N)

half <- z * sqrt(
  p * (1 - p) / N + z^2 / (4 * N^2)
) / (1 + z^2 / N)

exceedance$lower95 <- pmax(0, center - half)
exceedance$upper95 <- pmin(1, center + half)

write_table(
  exceedance, "FDP_exceedance_by_scenario.csv"
)

# ============================================================
# 9. Cross-method shared extreme events
# ============================================================

shared_events <- diagnostics %>%
  group_by(simulator, n, prop_de) %>%
  summarise(
    datasets = n(),
    any_method_FDP_gt_025 =
      sum(methods_FDP_gt_025 >= 1),
    multiple_methods_FDP_gt_025 =
      sum(methods_FDP_gt_025 >= 2),
    all_methods_FDP_gt_025 =
      sum(methods_FDP_gt_025 == 4),
    any_method_FDP_gt_050 =
      sum(methods_FDP_gt_050 >= 1),
    multiple_methods_FDP_gt_050 =
      sum(methods_FDP_gt_050 >= 2),
    all_methods_FDP_gt_050 =
      sum(methods_FDP_gt_050 == 4),
    maximum_observed_FDP = max(maximum_FDP),
    .groups = "drop"
  )

write_table(
  shared_events, "shared_extreme_FDP_events.csv"
)

extreme <- diagnostics %>%
  filter(maximum_FDP > 0.50) %>%
  arrange(desc(maximum_FDP))

write_table(
  extreme, "extreme_FDP_datasets.csv"
)

write_table(
  samples %>% filter(dataset %in% extreme$dataset),
  "extreme_FDP_sample_composition.csv"
)

write_table(
  metrics %>% filter(dataset %in% extreme$dataset),
  "extreme_FDP_method_results.csv"
)

# ============================================================
# 10. Cross-method FDP concordance
# ============================================================

wide <- metrics %>%
  select(dataset, simulator, n, prop_de, method, FDP) %>%
  pivot_wider(names_from = method, values_from = FDP)

scenarios <- split(
  wide,
  interaction(
    wide$simulator, wide$n, wide$prop_de,
    drop = TRUE
  )
)

concordance <- bind_rows(lapply(scenarios, function(z) {

  bind_rows(lapply(
    combn(methods, 2, simplify = FALSE),
    function(p) {

      data.frame(
        simulator = z$simulator[1],
        n = z$n[1],
        prop_de = z$prop_de[1],
        method1 = p[1],
        method2 = p[2],
        replicates = nrow(z),
        FDP_spearman = safe_cor(z[[p[1]]], z[[p[2]]]),
        shared_FDP_gt_025 =
          sum(z[[p[1]]] > 0.25 & z[[p[2]]] > 0.25),
        shared_FDP_gt_050 =
          sum(z[[p[1]]] > 0.50 & z[[p[2]]] > 0.50)
      )
    }
  ))
}))

write_table(
  concordance, "cross_method_FDP_concordance.csv"
)

# ============================================================
# 11. Exploratory associations with S2 baseline properties
# ============================================================

predictors <- c(
  "batch_total_variation",
  "baseline_median_abs_log2FC",
  "baseline_fraction_abs_log2FC_gt_1",
  "baseline_PC1_standardized_difference",
  "baseline_PC2_standardized_difference",
  "baseline_library_log2_ratio",
  "library_size_CV",
  "TMM_factor_range",
  "residual_mean_abs_correlation",
  "median_abs_injected_log2FC",
  "filtering_loss"
)

s2 <- diagnostics %>% filter(simulator == "S2")

s2_scenarios <- split(
  s2,
  interaction(s2$n, s2$prop_de, drop = TRUE)
)

associations <- bind_rows(lapply(s2_scenarios, function(z) {

  bind_rows(lapply(predictors, function(v) {

    data.frame(
      simulator = "S2",
      n = z$n[1],
      prop_de = z$prop_de[1],
      predictor = v,
      outcome = "mean_FDP_across_methods",
      complete_datasets = sum(
        is.finite(z[[v]]) &
        is.finite(z$mean_FDP_across_methods)
      ),
      spearman_rho = safe_cor(
        z[[v]], z$mean_FDP_across_methods
      )
    )
  }))
}))

write_table(
  associations, "S2_exploratory_FDP_associations.csv"
)

# ============================================================
# 12. Matched-size real reference comparison
# ============================================================

# Real reference subsets use n = 3 or 5 per group.
# They are randomized pseudo-groups from the same
# DBA/2J source pool, not independent external validation.

reference_records <- list()
k <- 0L

for (n_group in c(3L, 5L)) {

  for (r in seq_len(if (mode == "production") 50L else 5L)) {

    seed <- 260000L + n_group * 100L + r

    set.seed(seed)

    ids <- sample.int(
      ncol(reference$counts),
      2L * n_group
    )

    group <- sample(rep(
      c("Control", "Treatment"), each = n_group
    ))

    counts <- reference$counts[, ids, drop = FALSE]

    counts <- counts[
      rowSums(counts) >= 10, , drop = FALSE
    ]

    y <- normalize_tmm(counts)

    log_expression <- cpm(
      y, log = TRUE, prior.count = 2
    )

    corr <- correlation_diagnostics(
      log_expression, group, seed
    )

    k <- k + 1L

    reference_records[[k]] <- cbind(
      data.frame(
        simulator = "Real_reference",
        n = n_group,
        replicate = r,
        zero_fraction_retained = mean(counts == 0),
        median_library_size = median(colSums(counts))
      ),
      corr
    )
  }
}

real_reference <- bind_rows(reference_records)

write_table(
  real_reference, "matched_size_real_reference.csv"
)

# ============================================================
# 13. Scenario summary
# ============================================================

scenario_summary <- diagnostics %>%
  group_by(simulator, n, prop_de) %>%
  summarise(
    datasets = n(),
    median_zero_fraction =
      median(zero_fraction_retained),
    median_library_size =
      median(median_library_size),
    median_library_CV =
      median(library_size_CV),
    median_raw_abs_correlation =
      median(raw_mean_abs_correlation),
    median_residual_abs_correlation =
      median(residual_mean_abs_correlation),
    median_correlation_excess =
      median(residual_correlation_excess),
    median_abs_injected_log2FC =
      median(median_abs_injected_log2FC),
    mean_fraction_weak_effects =
      mean(fraction_injected_abs_log2FC_lt_05),
    mean_filtering_loss =
      mean(filtering_loss),
    mean_FDP = mean(mean_FDP_across_methods),
    maximum_FDP = max(maximum_FDP),
    .groups = "drop"
  )

write_table(
  scenario_summary, "scenario_realism_summary.csv"
)

# ============================================================
# 14. Publication-quality figures
# ============================================================

diagnostics$DE <- factor(
  paste0(100 * diagnostics$prop_de, "% DE"),
  levels = c("5% DE", "10% DE", "25% DE")
)

s2 <- diagnostics %>% filter(simulator == "S2")

# Figure 01: Library sizes

p1 <- ggplot(
  diagnostics,
  aes(factor(n), median_library_size, fill = simulator)
) +
  geom_boxplot() +
  facet_grid(simulator ~ DE) +
  scale_fill_manual(values = sim_colors) +
  scale_y_log10() +
  labs(
    title = "Sequencing-depth distributions",
    x = "Samples per group",
    y = "Median library size (log scale)"
  ) +
  plot_theme +
  theme(legend.position = "none")

save_plot(p1, "Figure_01_library_size")

# Figure 02: Count sparsity

p2 <- ggplot(
  diagnostics,
  aes(factor(n), zero_fraction_retained, fill = simulator)
) +
  geom_boxplot() +
  facet_grid(simulator ~ DE) +
  scale_fill_manual(values = sim_colors) +
  labs(
    title = "Count sparsity after common filtering",
    x = "Samples per group",
    y = "Fraction of zero counts"
  ) +
  plot_theme +
  theme(legend.position = "none")

save_plot(p2, "Figure_02_count_sparsity")

# Figure 03: Raw and residual dependence

corr_long <- diagnostics %>%
  select(
    simulator, n, DE,
    raw_mean_abs_correlation,
    residual_mean_abs_correlation
  ) %>%
  pivot_longer(
    cols = ends_with("correlation"),
    names_to = "correlation_type",
    values_to = "mean_abs_r"
  )

corr_long$correlation_type <- recode(
  corr_long$correlation_type,
  raw_mean_abs_correlation = "Raw",
  residual_mean_abs_correlation = "Group residualized"
)

p3 <- ggplot(
  corr_long,
  aes(factor(n), mean_abs_r, fill = correlation_type)
) +
  geom_boxplot(outlier.size = 0.6) +
  facet_grid(simulator ~ DE) +
  labs(
    title = "Gene-gene dependence before and after residualization",
    subtitle = "Non-injected genes; up to 500 variable genes per dataset",
    x = "Samples per group",
    y = "Mean absolute Pearson correlation",
    fill = "Expression"
  ) +
  plot_theme

save_plot(p3, "Figure_03_gene_correlation")

# Figure 04: Correlation relative to sample-size null

p4 <- ggplot(
  diagnostics,
  aes(factor(n), residual_correlation_excess,
      fill = simulator)
) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot() +
  facet_grid(simulator ~ DE) +
  scale_fill_manual(values = sim_colors) +
  labs(
    title = "Residual dependence relative to Gaussian null reference",
    subtitle = "Descriptive adjustment for residual-space dimension",
    x = "Samples per group",
    y = "Observed minus expected mean absolute correlation"
  ) +
  plot_theme +
  theme(legend.position = "none")

save_plot(p4, "Figure_04_residual_dependence")

# Figure 05: Injected effect-size differences

p5 <- ggplot(
  diagnostics,
  aes(factor(n), median_abs_injected_log2FC,
      fill = simulator)
) +
  geom_boxplot() +
  facet_grid(simulator ~ DE) +
  scale_fill_manual(values = sim_colors) +
  labs(
    title = "Injected effect-size distributions",
    x = "Samples per group",
    y = "Median absolute injected log2 fold change"
  ) +
  plot_theme +
  theme(legend.position = "none")

save_plot(p5, "Figure_05_injected_effect_sizes")

# Figure 06: FDP exceedance frequencies

ex_plot <- exceedance %>%
  filter(threshold %in% c(0.25, 0.50, 0.75)) %>%
  mutate(
    DE = paste0(100 * prop_de, "% DE"),
    threshold_label = paste0("FDP > ", threshold)
  )

p6 <- ggplot(
  ex_plot,
  aes(
    factor(n), exceedance_rate,
    color = method, group = method
  )
) +
  geom_point(position = position_dodge(0.5)) +
  geom_errorbar(
    aes(ymin = lower95, ymax = upper95),
    width = 0.15,
    position = position_dodge(0.5)
  ) +
  facet_grid(
    simulator + threshold_label ~ DE
  ) +
  scale_color_manual(values = method_colors) +
  labs(
    title = "Frequency of high-FDP events",
    subtitle = "Wilson 95% intervals; descriptive exceedance thresholds",
    x = "Samples per group",
    y = "Proportion of replicates",
    color = "Method"
  ) +
  plot_theme

save_plot(p6, "Figure_06_FDP_exceedance", 12, 13)

# Figure 07: Shared dataset-level extreme events

p7 <- ggplot(
  diagnostics,
  aes(
    factor(n),
    fill = factor(methods_FDP_gt_050)
  )
) +
  geom_bar(position = "fill") +
  facet_grid(simulator ~ DE) +
  labs(
    title = "Cross-method concentration of extreme FDP events",
    x = "Samples per group",
    y = "Fraction of datasets",
    fill = "Methods with FDP > 0.50"
  ) +
  plot_theme

save_plot(p7, "Figure_07_shared_extreme_events")

# Figure 08: Baseline expression imbalance

p8 <- ggplot(
  s2,
  aes(
    baseline_median_abs_log2FC,
    mean_FDP_across_methods,
    color = factor(n)
  )
) +
  geom_point(alpha = 0.65, size = 2) +
  facet_wrap(~ DE) +
  labs(
    title = "Baseline expression imbalance and realized FDP",
    subtitle = "S2 exploratory dataset-level association",
    x = "Median absolute baseline log2 expression difference",
    y = "Mean FDP across four methods",
    color = "Samples/group"
  ) +
  plot_theme

save_plot(p8, "Figure_08_baseline_imbalance")

# Figure 09: Batch allocation imbalance

p9 <- ggplot(
  s2,
  aes(
    batch_total_variation,
    mean_FDP_across_methods,
    color = factor(n)
  )
) +
  geom_point(alpha = 0.65, size = 2) +
  facet_wrap(~ DE) +
  labs(
    title = "Batch allocation imbalance and realized FDP",
    subtitle = "Exploratory association; not causal inference",
    x = "Total variation between group batch distributions",
    y = "Mean FDP across four methods",
    color = "Samples/group"
  ) +
  plot_theme

save_plot(p9, "Figure_09_batch_imbalance")

# Figure 10: Matched-size real reference comparison

real_plot <- bind_rows(
  diagnostics %>%
    filter(n %in% c(3, 5)) %>%
    select(
      simulator, n,
      residual_mean_abs_correlation
    ),
  real_reference %>%
    select(
      simulator, n,
      residual_mean_abs_correlation
    )
)

p10 <- ggplot(
  real_plot,
  aes(
    factor(n), residual_mean_abs_correlation,
    fill = simulator
  )
) +
  geom_boxplot(position = position_dodge(0.8)) +
  labs(
    title = "Residual dependence in simulations and real reference subsets",
    subtitle = "Matched sample sizes; simulation DE proportions pooled",
    x = "Samples per group",
    y = "Mean absolute residual correlation",
    fill = "Data source"
  ) +
  plot_theme

save_plot(p10, "Figure_10_real_reference_comparison")

# Figure 11: Exploratory association heatmap

associations$scenario <- paste0(
  "n=", associations$n,
  "; DE=", associations$prop_de * 100, "%"
)

p11 <- ggplot(
  associations,
  aes(scenario, predictor, fill = spearman_rho)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = ifelse(
      is.finite(spearman_rho),
      sprintf("%.2f", spearman_rho), "NA"
    )),
    size = 3
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-1, 1),
    na.value = "grey85"
  ) +
  labs(
    title = "Exploratory correlates of S2 false discovery proportions",
    subtitle = "Scenario-specific Spearman correlations",
    x = NULL,
    y = NULL,
    fill = "Spearman rho"
  ) +
  plot_theme +
  theme(
    axis.text.x = element_text(
      angle = 35, hjust = 1
    )
  )

save_plot(p11, "Figure_11_FDP_association_heatmap", 12, 8)

# Figure 12: Mean-variance diagnostic

p12 <- ggplot(
  diagnostics,
  aes(
    median_null_gene_mean,
    median_null_gene_variance,
    color = simulator
  )
) +
  geom_point(alpha = 0.55) +
  scale_x_log10() +
  scale_y_log10() +
  scale_color_manual(values = sim_colors) +
  facet_wrap(~ n) +
  labs(
    title = "Dataset-level mean-variance diagnostics",
    subtitle = "Median raw-count statistics among non-injected genes",
    x = "Median gene mean (log scale)",
    y = "Median gene variance (log scale)",
    color = "Simulator"
  ) +
  plot_theme

save_plot(p12, "Figure_12_mean_variance")

# ============================================================
# 15. Summary and reproducibility
# ============================================================

summary_table <- data.frame(
  metric = c(
    "Datasets audited",
    "Method evaluations independently checked",
    "S1 datasets",
    "S2 datasets",
    "Datasets with any FDP > 0.25",
    "Datasets with any FDP > 0.50",
    "Datasets with any FDP > 0.75",
    "Datasets with multiple methods FDP > 0.50",
    "Datasets with all four methods FDP > 0.50",
    "Maximum observed FDP",
    "S2 rank-deficient batch-adjusted designs",
    "Real reference subsets"
  ),
  value = c(
    nrow(diagnostics),
    nrow(metrics),
    sum(diagnostics$simulator == "S1"),
    sum(diagnostics$simulator == "S2"),
    sum(diagnostics$maximum_FDP > 0.25),
    sum(diagnostics$maximum_FDP > 0.50),
    sum(diagnostics$maximum_FDP > 0.75),
    sum(diagnostics$methods_FDP_gt_050 >= 2),
    sum(diagnostics$methods_FDP_gt_050 == 4),
    max(diagnostics$maximum_FDP),
    sum(
      !diagnostics$batch_design_full_rank,
      na.rm = TRUE
    ),
    nrow(real_reference)
  )
)

write_table(
  summary_table, "realism_audit_summary.csv"
)

input_files <- c(
  manifest_path,
  metrics_path,
  reference_path,
  "scripts/26_simulation_realism_diagnostics.R"
)

write_table(
  data.frame(
    file = input_files,
    md5 = unname(tools::md5sum(input_files))
  ),
  "input_checksums.csv"
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(table_dir, "sessionInfo.txt")
)

writeLines(
  c(
    paste("Execution date:", Sys.time()),
    paste("Mode:", mode),
    paste("Datasets audited:", nrow(diagnostics)),
    "No differential expression models refitted",
    "Common filter: total count >= 10",
    "Normalization: TMM logCPM, prior count 2",
    "Correlation: non-injected variable genes",
    "Maximum sampled genes per correlation audit: 500",
    "Residualization: intercept and treatment group",
    "Gaussian correlation reference is descriptive",
    "FDP independently recomputed from saved gene results",
    "Extreme FDP thresholds: descriptive, not hypothesis tests",
    "Exploratory associations calculated within scenarios",
    "No causal interpretation of baseline associations",
    "S2 truth represents injected effects",
    "Real reference subsets reuse the calibration source pool",
    "Real reference is not independent external validation",
    "S1 and S2 differ in effect-size distributions",
    "Correlation alone cannot explain simulator differences",
    "Original HPC results remain separate"
  ),
  file.path(table_dir, "diagnostic_parameters.txt")
)

cat("\n===== REALISM AUDIT SUMMARY =====\n")
print(summary_table, row.names = FALSE)

cat("\n===== SCENARIO REALISM SUMMARY =====\n")
print(scenario_summary, n = Inf, width = Inf)

cat("\n===== SHARED EXTREME FDP EVENTS =====\n")
print(shared_events, n = Inf, width = Inf)

cat("\n===== TOP EXTREME FDP DATASETS =====\n")

print(
  head(
    extreme[, c(
      "dataset", "simulator", "n", "prop_de",
      "maximum_FDP", "methods_FDP_gt_050",
      "batch_total_variation",
      "baseline_median_abs_log2FC"
    )],
    15
  ),
  row.names = FALSE
)

cat("\nTables:", table_dir, "\n")
cat("Figures:", figure_dir, "\n")
cat("\n===== SCRIPT 26 COMPLETED =====\n")

