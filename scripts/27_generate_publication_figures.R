#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 14, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 27_generate_publication_figures.R
# === BINF-6430 ACADEMIC HEADER END ===

options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(scales)
})

# ============================================================
# 1. Configuration
# ============================================================

root <- "tables/reviewer_validation"

mc_dir <- file.path(root, "monte_carlo/production")
sim_dir <- file.path(root, "simulation_realism/production")
bench_dir <- file.path(root, "simulation_benchmark/production")

main_dir <- "figures/publication/main"
supp_dir <- "figures/publication/supplementary"
table_dir <- "tables/publication"
report_dir <- "reports/publication"

for (d in c(main_dir, supp_dir, table_dir, report_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

methods <- c(
  "DESeq2", "edgeR_GLM_LRT",
  "edgeR_QL", "limma_voom"
)

method_labels <- c(
  DESeq2 = "DESeq2",
  edgeR_GLM_LRT = "edgeR LRT",
  edgeR_QL = "edgeR QL",
  limma_voom = "limma-voom"
)

method_colors <- c(
  DESeq2 = "#AA3377",
  edgeR_GLM_LRT = "#CC6677",
  edgeR_QL = "#4477AA",
  limma_voom = "#228833"
)

sim_colors <- c(
  S1 = "#4477AA",
  S2 = "#228833",
  Real_reference = "#AA3377"
)

alpha <- 0.05
input_files <- character()
figure_records <- list()

cat("====================================================\n")
cat("BINF-6430 PUBLICATION FIGURE GENERATION\n")
cat("No differential expression models will be refitted\n")
cat("====================================================\n")

# ============================================================
# 2. Utility functions
# ============================================================

read_checked <- function(path, required = character(),
                         expected_rows = NULL) {

  if (!file.exists(path)) {
    stop("Missing input: ", path)
  }

  x <- read.csv(path, check.names = FALSE)

  missing <- setdiff(required, names(x))

  if (length(missing)) {
    stop(
      "Missing columns in ", path, ": ",
      paste(missing, collapse = ", ")
    )
  }

  if (!is.null(expected_rows)) {
    stopifnot(nrow(x) == expected_rows)
  }

  input_files <<- unique(c(input_files, path))

  cat("Validated:", path, "(", nrow(x), "rows )\n")

  x
}

write_table <- function(x, name) {
  write.csv(
    x, file.path(table_dir, name),
    row.names = FALSE, na = ""
  )
}

pub_theme <- theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(
      face = "bold", size = 12
    ),
    plot.subtitle = element_text(
      size = 9, color = "grey30"
    ),
    axis.title = element_text(size = 10),
    axis.text = element_text(
      size = 9, color = "black"
    ),
    legend.position = "bottom",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 9),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(
      fill = "grey94", color = "grey70"
    ),
    strip.text = element_text(face = "bold"),
    plot.tag = element_text(
      face = "bold", size = 15
    ),
    plot.margin = margin(8, 10, 8, 10)
  )

method_scale <- function() {
  scale_color_manual(
    values = method_colors,
    breaks = methods,
    labels = method_labels
  )
}

method_fill <- function() {
  scale_fill_manual(
    values = method_colors,
    breaks = methods,
    labels = method_labels
  )
}

scenario_labels <- function(x) {
  x %>%
    mutate(
      method = factor(method, levels = methods),
      DE = factor(
        paste0(round(prop_de * 100), "% DE"),
        levels = c("5% DE", "10% DE", "25% DE")
      ),
      sample_size = factor(n, levels = c(3, 5, 6, 12))
    )
}

save_figure <- function(plot, name, panels,
                        width = 14, height = 10) {

  pdf_path <- file.path(main_dir, paste0(name, ".pdf"))
  png_path <- file.path(main_dir, paste0(name, ".png"))

  ggsave(
    pdf_path, plot,
    device = "pdf",
    width = width, height = height,
    units = "in", bg = "white"
  )

  ggsave(
    png_path, plot,
    width = width, height = height,
    units = "in", dpi = 600, bg = "white"
  )

  stopifnot(
    file.exists(pdf_path),
    file.exists(png_path),
    file.info(pdf_path)$size > 0,
    file.info(png_path)$size > 0
  )

  figure_records[[length(figure_records) + 1L]] <<-
    data.frame(
      figure = name,
      panels = panels,
      width_inches = width,
      height_inches = height,
      png_dpi = 600,
      pdf = pdf_path,
      png = png_path,
      pdf_md5 = unname(tools::md5sum(pdf_path)),
      png_md5 = unname(tools::md5sum(png_path))
    )

  cat("Saved:", name, "\n")

  invisible(gc())
}

assemble <- function(plots, title, subtitle = NULL) {

  wrap_plots(plots, ncol = 2) +
    plot_annotation(
      title = title,
      subtitle = subtitle,
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(
          face = "bold", size = 16
        ),
        plot.subtitle = element_text(size = 10)
      )
    )
}

# ============================================================
# 3. Load production results
# ============================================================

pooled <- read_checked(
  file.path(mc_dir, "pooled_stratified_performance.csv"),
  c(
    "method", "metric", "mean",
    "stratified_mcse", "ci_lower", "ci_upper"
  )
)

performance <- read_checked(
  file.path(mc_dir, "scenario_performance_MCSE.csv"),
  c(
    "simulator", "n", "prop_de", "method",
    "metric", "mean", "ci_lower", "ci_upper"
  ),
  540
)

metrics <- read_checked(
  file.path(bench_dir, "replicate_metrics.csv"),
  c(
    "dataset", "simulator", "n", "prop_de",
    "method", "FDP", "TPR_overall",
    "AUROC", "status", "cutoff"
  ),
  3000
)

diagnostics <- read_checked(
  file.path(sim_dir, "dataset_realism_diagnostics.csv"),
  c(
    "dataset", "simulator", "n", "prop_de",
    "median_library_size", "zero_fraction_retained",
    "residual_correlation_excess",
    "median_abs_injected_log2FC",
    "baseline_median_abs_log2FC",
    "baseline_fraction_abs_log2FC_gt_1",
    "batch_total_variation",
    "batch_design_full_rank",
    "mean_FDP_across_methods",
    "maximum_FDP", "methods_FDP_gt_050"
  ),
  750
)

real_reference <- read_checked(
  file.path(sim_dir, "matched_size_real_reference.csv"),
  c("simulator", "n", "residual_correlation_excess"),
  100
)

events <- read_checked(
  file.path(sim_dir, "shared_extreme_FDP_events.csv"),
  c(
    "simulator", "n", "prop_de", "datasets",
    "any_method_FDP_gt_025",
    "any_method_FDP_gt_050",
    "multiple_methods_FDP_gt_050",
    "all_methods_FDP_gt_050"
  ),
  15
)

exceedance <- read_checked(
  file.path(sim_dir, "FDP_exceedance_by_scenario.csv"),
  c(
    "simulator", "n", "prop_de", "method",
    "threshold", "exceedance_rate",
    "lower95", "upper95"
  ),
  300
)

associations <- read_checked(
  file.path(sim_dir, "S2_exploratory_FDP_associations.csv"),
  c("n", "prop_de", "predictor", "spearman_rho"),
  66
)

concordance <- read_checked(
  file.path(sim_dir, "cross_method_FDP_concordance.csv"),
  c(
    "simulator", "n", "prop_de",
    "method1", "method2", "FDP_spearman"
  ),
  90
)

realism <- read_checked(
  file.path(sim_dir, "scenario_realism_summary.csv"),
  expected_rows = 15
)

extreme <- read_checked(
  file.path(sim_dir, "extreme_FDP_datasets.csv"),
  c("dataset", "maximum_FDP", "methods_FDP_gt_050"),
  22
)

# ============================================================
# 4. Integrity checks
# ============================================================

stopifnot(
  !anyDuplicated(metrics[, c("dataset", "method")]),
  !anyDuplicated(diagnostics$dataset),
  all(metrics$status == "success"),
  all(metrics$cutoff == alpha),
  all(table(metrics$dataset) == 4L),
  all(table(metrics$method) == 750L),
  setequal(metrics$dataset, diagnostics$dataset),
  all(is.finite(metrics$FDP)),
  all(metrics$FDP >= 0 & metrics$FDP <= 1),
  all(metrics$TPR_overall >= 0 &
        metrics$TPR_overall <= 1),
  sum(diagnostics$simulator == "S1") == 450L,
  sum(diagnostics$simulator == "S2") == 300L,
  all(extreme$maximum_FDP > 0.50),
  setequal(
    extreme$dataset,
    diagnostics$dataset[diagnostics$maximum_FDP > 0.50]
  )
)

scenario_counts <- metrics %>%
  count(simulator, n, prop_de, method)

stopifnot(
  nrow(scenario_counts) == 60L,
  all(scenario_counts$nn == 50L)
)

cat("Production integrity checks: PASS\n")

metrics <- scenario_labels(metrics)
performance <- scenario_labels(performance)
exceedance <- scenario_labels(exceedance)

diagnostics <- diagnostics %>%
  mutate(
    DE = factor(
      paste0(round(prop_de * 100), "% DE"),
      levels = c("5% DE", "10% DE", "25% DE")
    )
  )

s2 <- diagnostics %>% filter(simulator == "S2")

# ============================================================
# 5. Figure 1: Experimental design
# ============================================================

batch_path <- file.path(root, "strain_by_batch.csv")

batch_raw <- read_checked(batch_path, expected_rows = 2)

names(batch_raw)[1] <- "strain"

batch_long <- batch_raw %>%
  pivot_longer(
    -strain,
    names_to = "batch",
    values_to = "samples"
  )

stopifnot(
  sum(batch_long$samples) == 21L,
  all(batch_long$samples > 0)
)

# Reconstruct design matrices from verified sample counts.
# Individual sample identities are not required for rank checks.

pheno <- batch_long %>%
  uncount(samples) %>%
  mutate(
    strain = factor(strain),
    batch = factor(batch)
  )

designs <- list(
  "Strain only" = model.matrix(~ strain, pheno),
  "Batch + strain" = model.matrix(~ batch + strain, pheno),
  "Batch x strain" = model.matrix(~ batch * strain, pheno)
)

design_summary <- bind_rows(
  lapply(names(designs), function(k) {

    X <- designs[[k]]

    data.frame(
      model = k,
      samples = nrow(X),
      columns = ncol(X),
      rank = qr(X)$rank,
      residual_df = nrow(X) - qr(X)$rank,
      full_rank = qr(X)$rank == ncol(X)
    )
  })
)

p1a <- ggplot(
  batch_long,
  aes(batch, samples, fill = strain)
) +
  geom_col(position = "dodge", width = 0.7) +
  labs(
    title = "Bottomly sample composition",
    x = "Sequencing batch",
    y = "Number of samples",
    fill = "Strain"
  ) +
  pub_theme

p1b <- ggplot(
  batch_long,
  aes(batch, strain, fill = samples)
) +
  geom_tile(color = "white") +
  geom_text(aes(label = samples), size = 5) +
  scale_fill_gradient(low = "#EDF4FA", high = "#4477AA") +
  labs(
    title = "Strain-by-batch allocation",
    x = "Batch", y = "Strain", fill = "Samples"
  ) +
  pub_theme

p1c <- design_summary %>%
  select(model, rank, residual_df) %>%
  pivot_longer(
    -model,
    names_to = "component",
    values_to = "df"
  ) %>%
  ggplot(aes(model, df, fill = component)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Design rank and residual degrees of freedom",
    x = NULL, y = "Dimensions",
    fill = "Component"
  ) +
  pub_theme

rank_summary <- s2 %>%
  count(batch_design_full_rank, name = "datasets") %>%
  mutate(
    design = ifelse(
      batch_design_full_rank,
      "Full rank", "Rank deficient"
    )
  )

p1d <- ggplot(
  rank_summary,
  aes(design, datasets, fill = design)
) +
  geom_col(width = 0.6) +
  geom_text(aes(label = datasets), vjust = -0.4) +
  scale_fill_manual(
    values = c(
      "Full rank" = "#4477AA",
      "Rank deficient" = "#CC6677"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "S2 batch-adjusted design identifiability",
    x = NULL, y = "Simulation datasets"
  ) +
  pub_theme +
  theme(legend.position = "none")

fig1 <- assemble(
  list(p1a, p1b, p1c, p1d),
  "Experimental design and batch identifiability"
)

save_figure(fig1, "Figure_01_experimental_design", 4)

write_table(batch_long, "Table_01_sample_composition.csv")
write_table(design_summary, "Table_01_design_rank.csv")
write_table(rank_summary, "Table_01_S2_identifiability.csv")

# ============================================================
# 6. Figure 2: Batch-adjustment consequences
# ============================================================

# Locate the actual comparison table using its column names.
# Stop explicitly if no compatible table is available.

candidate_files <- list.files(
  file.path(root, "batch_DE"),
  pattern = "\\.csv$",
  full.names = TRUE
)

normalize_name <- function(x) {
  tolower(gsub("[^a-zA-Z0-9]", "", x))
}

aliases <- list(
  method = c("method"),
  unadjusted = c(
    "unadjusted", "unadj", "unadjustedDEGs",
    "unadjustedsignificant", "unadjustedcount",
    "significantunadjusted", "DEGunadjusted",
    "nDEunadjusted", "unadjusteddiscoveries"
  ),
  adjusted = c(
    "adjusted", "adj", "adjustedDEGs",
    "adjustedsignificant", "adjustedcount",
    "significantadjusted", "DEGadjusted",
    "nDEadjusted", "adjusteddiscoveries"
  ),
  shared = c("shared", "sharedDEGs", "sharedsignificant"),
  jaccard = c("jaccard", "jaccardsimilarity"),
  pearson = c(
    "Pearson", "PearsonLFC", "LFCpearson",
    "Pearsonlog2FC", "log2FCpearson"
  ),
  spearman = c(
    "Spearman", "SpearmanLFC", "LFCspearman",
    "Spearmanlog2FC", "log2FCspearman"
  )
)

match_column <- function(nms, alternatives) {
  hit <- which(
    normalize_name(nms) %in% normalize_name(alternatives)
  )
  if (length(hit)) nms[hit[1]] else NA_character_
}

batch_comparison <- NULL
comparison_path <- NULL

for (path in candidate_files) {

  header <- names(read.csv(
    path, nrows = 0, check.names = FALSE
  ))

  mapping <- vapply(
    aliases,
    function(a) match_column(header, a),
    character(1)
  )

  if (all(!is.na(mapping))) {

    z <- read.csv(path, check.names = FALSE)

    if (nrow(z) != 4L) next

    z <- z[, unname(mapping), drop = FALSE]
    names(z) <- names(mapping)

    if (!setequal(z$method, methods)) next

    batch_comparison <- z
    comparison_path <- path

    break
  }
}

if (is.null(batch_comparison)) {

  cat("\nAvailable batch comparison schemas:\n")

  for (path in candidate_files) {
    cat(
      basename(path), ": ",
      paste(names(read.csv(path, nrows = 0)),
            collapse = " | "),
      "\n"
    )
  }

  stop(
    "No compatible batch comparison schema found. ",
    "Review the printed columns before extending aliases."
  )
}

input_files <- unique(c(input_files, comparison_path))

bc <- batch_comparison %>%
  mutate(
    method = factor(method, levels = methods),
    percent_increase =
      100 * (adjusted - unadjusted) / unadjusted,
    adjusted_only = adjusted - shared,
    unadjusted_only = unadjusted - shared
  )

stopifnot(
  all(bc$shared <= bc$adjusted),
  all(bc$shared <= bc$unadjusted),
  all(bc$jaccard >= 0 & bc$jaccard <= 1)
)

p2a <- bc %>%
  select(method, unadjusted, adjusted) %>%
  pivot_longer(
    -method, names_to = "model",
    values_to = "discoveries"
  ) %>%
  ggplot(aes(method, discoveries, fill = model)) +
  geom_col(position = "dodge") +
  scale_x_discrete(labels = method_labels) +
  scale_fill_manual(
    values = c(
      unadjusted = "#BBBBBB",
      adjusted = "#4477AA"
    )
  ) +
  labs(
    title = "Differential expression discoveries",
    x = NULL, y = "Significant genes",
    fill = "Model"
  ) +
  pub_theme

p2b <- ggplot(
  bc, aes(method, percent_increase, fill = method)
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = sprintf("%.1f%%", percent_increase)),
    vjust = -0.4, size = 3.5
  ) +
  scale_x_discrete(labels = method_labels) +
  method_fill() +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Change in discovery counts",
    x = NULL, y = "Percentage increase"
  ) +
  pub_theme +
  theme(legend.position = "none")

p2c <- bc %>%
  select(method, shared, adjusted_only, unadjusted_only) %>%
  pivot_longer(
    -method, names_to = "membership",
    values_to = "genes"
  ) %>%
  ggplot(aes(method, genes, fill = membership)) +
  geom_col() +
  scale_x_discrete(labels = method_labels) +
  scale_fill_manual(
    values = c(
      shared = "#4477AA",
      adjusted_only = "#228833",
      unadjusted_only = "#CC6677"
    )
  ) +
  labs(
    title = "Discovery membership transitions",
    x = NULL, y = "Genes", fill = "Membership"
  ) +
  pub_theme

p2d <- bc %>%
  select(method, pearson, spearman) %>%
  pivot_longer(
    -method, names_to = "correlation",
    values_to = "value"
  ) %>%
  ggplot(aes(method, value, color = correlation)) +
  geom_point(
    position = position_dodge(width = 0.35),
    size = 3
  ) +
  scale_x_discrete(labels = method_labels) +
  labs(
    title = "Fold-change concordance between models",
    x = NULL, y = "Correlation",
    color = "Statistic"
  ) +
  pub_theme

fig2 <- assemble(
  list(p2a, p2b, p2c, p2d),
  "Statistical consequences of batch adjustment",
  "Bottomly real-data analysis; discovery counts are not accuracy estimates."
)

save_figure(fig2, "Figure_02_batch_adjustment", 4)

write_table(bc, "Table_02_batch_adjustment.csv")

# ============================================================
# 7. Figure 3: Benchmark performance
# ============================================================

pooled$method <- factor(pooled$method, levels = methods)

pooled_plot <- function(metric_name, title, y_label,
                        percent = TRUE) {

  z <- pooled %>% filter(metric == metric_name)

  stopifnot(
    nrow(z) == 4L,
    all(is.finite(z$mean)),
    all(z$ci_lower <= z$mean),
    all(z$ci_upper >= z$mean)
  )

  p <- ggplot(
    z, aes(method, mean, color = method)
  ) +
    geom_point(size = 3.5) +
    geom_errorbar(
      aes(ymin = ci_lower, ymax = ci_upper),
      width = 0.16
    ) +
    scale_x_discrete(labels = method_labels) +
    method_scale() +
    labs(title = title, x = NULL, y = y_label) +
    pub_theme +
    theme(legend.position = "none")

  if (percent) {
    p <- p + scale_y_continuous(
      labels = label_percent(accuracy = 1)
    )
  }

  if (metric_name == "FDP") {
    p <- p + geom_hline(
      yintercept = alpha,
      linetype = 2, color = "grey30"
    )
  }

  p
}

p3a <- pooled_plot(
  "FDP", "Pooled empirical FDR", "Mean FDP"
)

p3b <- pooled_plot(
  "TPR_overall", "Overall statistical power",
  "Overall TPR"
)

p3c <- pooled_plot(
  "AUROC", "Discrimination performance",
  "AUROC", percent = FALSE
)

p3d <- ggplot(
  metrics,
  aes(method, elapsed_seconds, fill = method)
) +
  geom_boxplot(outlier.size = 0.3) +
  scale_x_discrete(labels = method_labels) +
  scale_y_log10() +
  method_fill() +
  labs(
    title = "Computational runtime",
    x = NULL, y = "Seconds per evaluation (log scale)"
  ) +
  pub_theme +
  theme(legend.position = "none")

fig3 <- assemble(
  list(p3a, p3b, p3c, p3d),
  "Comparative RNA-seq benchmark performance",
  paste(
    "750 datasets per method;",
    "equal scenario weights and approximate 95% Monte Carlo intervals."
  )
)

save_figure(fig3, "Figure_03_benchmark_performance", 4)

write_table(pooled, "Table_03_benchmark_performance.csv")

# ============================================================
# 8. Figure 4: Simulation realism
# ============================================================

matched <- bind_rows(
  diagnostics %>%
    filter(n %in% c(3, 5)) %>%
    select(simulator, n, residual_correlation_excess),
  real_reference %>%
    select(simulator, n, residual_correlation_excess)
)

p4a <- ggplot(
  diagnostics,
  aes(factor(n), median_library_size, fill = simulator)
) +
  geom_boxplot(outlier.size = 0.4) +
  scale_fill_manual(values = sim_colors) +
  scale_y_log10() +
  labs(
    title = "Sequencing-depth distributions",
    x = "Samples per group",
    y = "Median library size",
    fill = "Simulator"
  ) +
  pub_theme

p4b <- ggplot(
  diagnostics,
  aes(factor(n), zero_fraction_retained, fill = simulator)
) +
  geom_boxplot(outlier.size = 0.4) +
  scale_fill_manual(values = sim_colors) +
  scale_y_continuous(labels = label_percent()) +
  labs(
    title = "Count sparsity after filtering",
    x = "Samples per group",
    y = "Zero-count fraction",
    fill = "Simulator"
  ) +
  pub_theme

p4c <- ggplot(
  matched,
  aes(factor(n), residual_correlation_excess,
      fill = simulator)
) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(
    values = sim_colors,
    labels = c(
      S1 = "S1", S2 = "S2",
      Real_reference = "Real reference"
    )
  ) +
  labs(
    title = "Matched-size residual dependence",
    subtitle = "Real subsets reuse the calibration source pool",
    x = "Samples per group",
    y = "Excess absolute residual correlation",
    fill = "Data source"
  ) +
  pub_theme

p4d <- ggplot(
  diagnostics,
  aes(simulator, median_abs_injected_log2FC,
      fill = simulator)
) +
  geom_boxplot(outlier.size = 0.4) +
  scale_fill_manual(values = sim_colors) +
  labs(
    title = "Injected effect-size differences",
    x = NULL,
    y = "Dataset median absolute injected log2FC"
  ) +
  pub_theme +
  theme(legend.position = "none")

fig4 <- assemble(
  list(p4a, p4b, p4c, p4d),
  "Simulation realism and injected effect sizes"
)

save_figure(fig4, "Figure_04_simulation_realism", 4)

write_table(realism, "Table_04_simulation_realism.csv")

# ============================================================
# 9. Figure 5: Extreme FDP events
# ============================================================

p5a <- ggplot(
  metrics,
  aes(method, FDP, fill = method)
) +
  geom_hline(
    yintercept = alpha, linetype = 2
  ) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~ simulator) +
  scale_x_discrete(labels = method_labels) +
  scale_y_continuous(labels = label_percent()) +
  method_fill() +
  labs(
    title = "Realized false discovery proportions",
    x = NULL, y = "FDP"
  ) +
  pub_theme +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

p5b <- exceedance %>%
  filter(simulator == "S2", threshold == 0.50) %>%
  ggplot(
    aes(factor(n), exceedance_rate, color = method)
  ) +
  geom_point(
    position = position_dodge(width = 0.5)
  ) +
  geom_errorbar(
    aes(ymin = lower95, ymax = upper95),
    position = position_dodge(width = 0.5),
    width = 0.15
  ) +
  facet_wrap(~ DE) +
  method_scale() +
  scale_y_continuous(labels = label_percent()) +
  labs(
    title = "Probability of FDP exceeding 50%",
    subtitle = "Wilson 95% intervals",
    x = "Samples per group",
    y = "Replicate exceedance rate",
    color = "Method"
  ) +
  pub_theme

event_plot <- diagnostics %>%
  count(
    simulator, methods_FDP_gt_050,
    name = "datasets"
  ) %>%
  group_by(simulator) %>%
  mutate(proportion = datasets / sum(datasets)) %>%
  ungroup()

p5c <- ggplot(
  event_plot,
  aes(
    simulator, proportion,
    fill = factor(methods_FDP_gt_050)
  )
) +
  geom_col() +
  scale_y_continuous(labels = label_percent()) +
  scale_fill_manual(
    values = c(
      "0" = "#DDDDDD",
      "1" = "#DDCC77",
      "2" = "#CC6677",
      "3" = "#AA3377",
      "4" = "#882255"
    ),
    drop = FALSE
  ) +
  labs(
    title = "Shared extreme FDP events",
    x = NULL, y = "Fraction of datasets",
    fill = "Methods with FDP > 50%"
  ) +
  pub_theme

selected <- concordance %>%
  filter(
    simulator == "S2",
    n == 3,
    abs(prop_de - 0.05) < 1e-10
  )

stopifnot(nrow(selected) == 6L)

cor_matrix <- bind_rows(
  selected %>%
    transmute(
      method1, method2, rho = FDP_spearman
    ),
  selected %>%
    transmute(
      method1 = method2,
      method2 = method1,
      rho = FDP_spearman
    ),
  data.frame(
    method1 = methods,
    method2 = methods,
    rho = 1
  )
)

cor_matrix$method1 <- factor(
  cor_matrix$method1, levels = methods
)

cor_matrix$method2 <- factor(
  cor_matrix$method2, levels = rev(methods)
)

p5d <- ggplot(
  cor_matrix, aes(method1, method2, fill = rho)
) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 4) +
  scale_fill_gradient2(
    low = "#B2182B", mid = "white",
    high = "#67A9CF",
    midpoint = 0, limits = c(-1, 1)
  ) +
  scale_x_discrete(labels = method_labels) +
  scale_y_discrete(labels = method_labels) +
  coord_equal() +
  labs(
    title = "Cross-method FDP concordance",
    subtitle = "S2: n = 3 per group; 5% injected DE",
    x = NULL, y = NULL, fill = "Spearman rho"
  ) +
  pub_theme +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

fig5 <- assemble(
  list(p5a, p5b, p5c, p5d),
  "Extreme false discovery events and method concordance",
  "False positives are defined relative to injected simulation truth."
)

save_figure(fig5, "Figure_05_extreme_FDP", 4)

write_table(events, "Table_05_extreme_FDP.csv")
write_table(concordance, "Table_05_FDP_concordance.csv")

# ============================================================
# 10. Figure 6: Exploratory FDP associations
# ============================================================

p6a <- ggplot(
  s2,
  aes(
    baseline_fraction_abs_log2FC_gt_1,
    mean_FDP_across_methods,
    color = factor(n)
  )
) +
  geom_point(alpha = 0.65, size = 1.7) +
  facet_wrap(~ DE) +
  scale_x_continuous(labels = label_percent()) +
  scale_y_continuous(labels = label_percent()) +
  labs(
    title = "Baseline expression imbalance",
    x = "Non-injected genes with baseline |log2FC| > 1",
    y = "Mean FDP across methods",
    color = "Samples/group"
  ) +
  pub_theme

p6b <- ggplot(
  s2,
  aes(
    batch_total_variation,
    mean_FDP_across_methods,
    color = factor(n)
  )
) +
  geom_point(alpha = 0.65, size = 1.7) +
  facet_wrap(~ DE) +
  scale_y_continuous(labels = label_percent()) +
  labs(
    title = "Batch allocation imbalance",
    x = "Batch total variation",
    y = "Mean FDP across methods",
    color = "Samples/group"
  ) +
  pub_theme

selected_predictors <- c(
  baseline_fraction_abs_log2FC_gt_1 =
    "Baseline |log2FC| > 1",
  baseline_median_abs_log2FC =
    "Median baseline |log2FC|",
  batch_total_variation =
    "Batch imbalance",
  baseline_PC1_standardized_difference =
    "Baseline PC1 difference",
  residual_mean_abs_correlation =
    "Residual gene correlation",
  median_abs_injected_log2FC =
    "Injected effect size"
)

heat <- associations %>%
  filter(predictor %in% names(selected_predictors)) %>%
  mutate(
    scenario = paste0(
      "n=", n, "\n", round(prop_de * 100), "% DE"
    ),
    predictor_label = unname(
      selected_predictors[predictor]
    )
  )

stopifnot(nrow(heat) == 36L)

heat$predictor_label <- factor(
  heat$predictor_label,
  levels = rev(unname(selected_predictors))
)

p6c <- ggplot(
  heat,
  aes(scenario, predictor_label, fill = spearman_rho)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = sprintf("%.2f", spearman_rho)),
    size = 3
  ) +
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#67A9CF",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  labs(
    title = "Scenario-specific FDP associations",
    x = NULL, y = NULL,
    fill = "Spearman rho"
  ) +
  pub_theme

p6d <- ggplot(
  s2,
  aes(
    factor(batch_design_full_rank),
    mean_FDP_across_methods,
    fill = factor(batch_design_full_rank)
  )
) +
  geom_boxplot(outlier.size = 0.5) +
  geom_jitter(
    width = 0.12, alpha = 0.25, size = 1
  ) +
  scale_x_discrete(
    labels = c(
      "FALSE" = "Rank deficient",
      "TRUE" = "Full rank"
    )
  ) +
  scale_fill_manual(
    values = c(
      "FALSE" = "#CC6677",
      "TRUE" = "#4477AA"
    )
  ) +
  scale_y_continuous(labels = label_percent()) +
  labs(
    title = "FDP and batch-design identifiability",
    x = "Batch-adjusted design",
    y = "Mean FDP across methods"
  ) +
  pub_theme +
  theme(legend.position = "none")

fig6 <- assemble(
  list(p6a, p6b, p6c, p6d),
  "Exploratory correlates of FDP inflation",
  "Observational associations within the S2 simulation framework; not causal estimates."
)

save_figure(fig6, "Figure_06_FDP_associations", 4)

write_table(
  associations,
  "Table_06_FDP_associations.csv"
)

# ============================================================
# 11. Preserve supplementary figures
# ============================================================

source_root <- "figures/reviewer_validation"

supp_files <- list.files(
  source_root,
  pattern = "\\.(pdf|png)$",
  recursive = TRUE,
  full.names = TRUE
)

supp_files <- supp_files[
  !grepl("/pilot/", supp_files, fixed = TRUE)
]

supp_manifest <- bind_rows(lapply(supp_files, function(p) {

  relative <- substring(p, nchar(source_root) + 2L)

  destination <- file.path(supp_dir, relative)

  dir.create(
    dirname(destination),
    recursive = TRUE,
    showWarnings = FALSE
  )

  copied <- file.copy(
    p, destination, overwrite = TRUE
  )

  stopifnot(
    copied,
    identical(
      unname(tools::md5sum(p)),
      unname(tools::md5sum(destination))
    )
  )

  data.frame(
    source = p,
    destination = destination,
    md5 = unname(tools::md5sum(destination))
  )
}))

write_table(
  supp_manifest,
  "supplementary_figure_manifest.csv"
)

# ============================================================
# 12. Publication captions
# ============================================================

captions <- c(
  "# Publication Figure Captions",
  "",
  "Magali Eisik and Md Tariqul Islam",
  "BINF-6430 Transcriptomics, Northeastern University",
  "",
  "## Figure 1. Experimental design and batch identifiability",
  "",
  "(A) Bottomly sample counts by strain and batch.",
  "(B) Strain-by-batch allocation matrix.",
  "(C) Design rank and residual degrees of freedom.",
  "(D) Identifiability of S2 batch-adjusted designs.",
  "",
  "## Figure 2. Statistical consequences of batch adjustment",
  "",
  "(A) Significant gene counts before and after adjustment.",
  "(B) Relative increase in discovery counts.",
  "(C) Shared and model-specific discovery membership.",
  "(D) Pearson and Spearman fold-change concordance.",
  "Discovery counts do not establish biological accuracy.",
  "",
  "## Figure 3. Comparative RNA-seq benchmark performance",
  "",
  "(A) Empirical FDR with nominal 5% reference.",
  "(B) Overall TPR including losses from filtering.",
  "(C) AUROC calculated using method-specific tested genes.",
  "(D) Per-evaluation runtime on the local workstation.",
  "Intervals quantify approximate Monte Carlo uncertainty.",
  "Pooled estimates use equal weights across 15 scenarios.",
  "",
  "## Figure 4. Simulation realism and injected effects",
  "",
  "(A) Sequencing-depth distributions.",
  "(B) Count sparsity after common filtering.",
  "(C) Residual dependence relative to a Gaussian reference.",
  "(D) Dataset median absolute injected log2 fold changes.",
  "Real reference subsets reuse the calibration source pool.",
  "",
  "## Figure 5. Extreme false discovery events",
  "",
  "(A) FDP distributions across simulation frameworks.",
  "(B) S2 exceedance rates above 50% FDP with Wilson intervals.",
  "(C) Number of methods exhibiting extreme FDP per dataset.",
  "(D) Pairwise Spearman FDP concordance in the S2 n=3, 5% DE scenario.",
  "False positives are defined relative to injected truth.",
  "",
  "## Figure 6. Exploratory correlates of FDP inflation",
  "",
  "(A) Baseline expression imbalance among non-injected genes.",
  "(B) Batch allocation imbalance and mean FDP.",
  "(C) Selected scenario-specific Spearman associations.",
  "(D) FDP distributions by batch-design identifiability.",
  "Associations are exploratory and do not establish causality.",
  ""
)

writeLines(
  captions,
  file.path(report_dir, "figure_captions.md")
)

# ============================================================
# 13. Publication results summary
# ============================================================

pooled_summary <- pooled %>%
  filter(metric %in% c("FDP", "TPR_overall", "AUROC")) %>%
  select(method, metric, mean) %>%
  pivot_wider(names_from = metric, values_from = mean)

summary_lines <- c(
  "# Publication Results Summary",
  "",
  "## Production benchmark",
  "",
  sprintf("- Simulation datasets: %d", nrow(diagnostics)),
  sprintf("- Method evaluations: %d", nrow(metrics)),
  sprintf("- Successful evaluations: %d",
          sum(metrics$status == "success")),
  "",
  "| Method | Empirical FDR | Overall TPR | AUROC |",
  "|---|---:|---:|---:|"
)

for (i in seq_len(nrow(pooled_summary))) {

  z <- pooled_summary[i, ]

  summary_lines <- c(
    summary_lines,
    sprintf(
      "| %s | %.2f%% | %.2f%% | %.4f |",
      as.character(z$method),
      100 * z$FDP,
      100 * z$TPR_overall,
      z$AUROC
    )
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "## Extreme FDP investigation",
  "",
  sprintf(
    "- Datasets with any FDP > 50%%: %d",
    sum(diagnostics$maximum_FDP > 0.50)
  ),
  sprintf(
    "- Maximum observed FDP: %.2f%%",
    100 * max(diagnostics$maximum_FDP)
  ),
  sprintf(
    "- Datasets with multiple methods above 50%% FDP: %d",
    sum(diagnostics$methods_FDP_gt_050 >= 2)
  ),
  sprintf(
    "- Datasets with all four methods above 50%% FDP: %d",
    sum(diagnostics$methods_FDP_gt_050 == 4)
  ),
  sprintf(
    "- Rank-deficient S2 designs: %d",
    sum(!s2$batch_design_full_rank)
  ),
  "",
  "## Interpretation limitations",
  "",
  "- Pooled performance is conditional on the chosen scenario mixture.",
  "- Monte Carlo intervals do not represent population-level biological uncertainty.",
  "- S1 and S2 differ in more than gene-gene dependence.",
  "- S2 ground truth identifies injected rather than all observed group effects.",
  "- Exploratory associations are not causal effects.",
  "- Batch-adjusted S2 sensitivity analysis is not included in this script."
)

writeLines(
  summary_lines,
  file.path(report_dir, "publication_results_summary.md")
)

# ============================================================
# 14. Provenance and final checks
# ============================================================

figure_manifest <- bind_rows(figure_records)

stopifnot(
  nrow(figure_manifest) == 6L,
  sum(figure_manifest$panels) == 24L,
  all(file.exists(figure_manifest$pdf)),
  all(file.exists(figure_manifest$png))
)

write_table(
  figure_manifest,
  "figure_manifest.csv"
)

input_files <- unique(c(
  input_files,
  "scripts/27_generate_publication_figures.R"
))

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

cat("\n===== PUBLICATION OUTPUT SUMMARY =====\n")

print(data.frame(
  metric = c(
    "Main figures",
    "Analytical panels",
    "Main PDF files",
    "Main PNG files",
    "Supplementary figure files",
    "Validated input files",
    "New DE model fits"
  ),
  value = c(
    nrow(figure_manifest),
    sum(figure_manifest$panels),
    nrow(figure_manifest),
    nrow(figure_manifest),
    nrow(supp_manifest),
    length(input_files),
    0
  )
), row.names = FALSE)

cat("\n===== SCRIPT 27 COMPLETED =====\n")

