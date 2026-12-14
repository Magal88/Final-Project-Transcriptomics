#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 25_monte_carlo_evaluation.R
# === BINF-6430 ACADEMIC HEADER END ===

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
})

# ============================================================
# 1. Configuration
# ============================================================

root <- "tables/reviewer_validation"

input <- file.path(
  root,
  "simulation_benchmark/production/replicate_metrics.csv"
)

manifest_path <- file.path(
  root,
  "simulation_generation/production/simulation_manifest.csv"
)

table_dir <- file.path(
  root,
  "monte_carlo/production"
)

figure_dir <- paste0(
  "figures/reviewer_validation/",
  "monte_carlo/production"
)

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

alpha <- 0.05

methods <- c(
  "DESeq2",
  "edgeR_GLM_LRT",
  "edgeR_QL",
  "limma_voom"
)

metrics <- c(
  "FDP",
  "TPR_conditional",
  "TPR_overall",
  "AUROC",
  "filtering_loss",
  "precision",
  "FPR_conditional",
  "calls",
  "elapsed_seconds"
)

bounded_metrics <- c(
  "FDP",
  "TPR_conditional",
  "TPR_overall",
  "AUROC",
  "filtering_loss",
  "precision",
  "FPR_conditional"
)

x <- read.csv(input)
manifest <- read.csv(manifest_path)

required <- c(
  "dataset", "simulator", "n", "prop_de",
  "replicate", "method", "status",
  "cutoff", "zero_discoveries",
  "genes_retained", "genes_tested",
  metrics
)

stopifnot(
  all(required %in% names(x)),
  nrow(x) == 3000L,
  nrow(manifest) == 750L,
  !anyDuplicated(manifest$dataset),
  !anyDuplicated(x[, c("dataset", "method")]),
  setequal(x$dataset, manifest$dataset),
  setequal(x$method, methods),
  all(x$status == "success"),
  all(x$cutoff == alpha),
  all(table(x$dataset) == 4L)
)

idx <- match(x$dataset, manifest$dataset)

stopifnot(
  all(x$simulator == manifest$simulator[idx]),
  all(x$n == manifest$n[idx]),
  all(x$prop_de == manifest$prop_de[idx]),
  all(x$replicate == manifest$replicate[idx])
)

x$scenario <- sprintf(
  "%s_n%02d_DE%02d",
  x$simulator,
  x$n,
  round(x$prop_de * 100)
)

stopifnot(
  length(unique(x$scenario)) == 15L,
  all(table(x$scenario, x$method) == 50L)
)

x$method <- factor(x$method, levels = methods)

cat("====================================================\n")
cat("BINF-6430 MONTE CARLO STATISTICAL EVALUATION\n")
cat("Authors: Magali Eisik and Md Tariqul Islam\n")
cat("Datasets:", length(unique(x$dataset)), "\n")
cat("Evaluations:", nrow(x), "\n")
cat("Scenarios:", length(unique(x$scenario)), "\n")
cat("====================================================\n")

# ============================================================
# 2. Monte Carlo summary helper
# ============================================================

mc_summary <- function(v, bounded = FALSE) {

  attempted <- length(v)

  v <- v[is.finite(v)]

  n <- length(v)

  if (n == 0L) {
    return(data.frame(
      attempted = attempted,
      available = 0L,
      missing = attempted,
      mean = NA_real_,
      sd = NA_real_,
      mcse = NA_real_,
      ci_lower = NA_real_,
      ci_upper = NA_real_,
      median = NA_real_,
      q025 = NA_real_,
      q975 = NA_real_
    ))
  }

  mu <- mean(v)

  s <- if (n > 1L) sd(v) else NA_real_

  se <- s / sqrt(n)

  half <- if (n > 1L) {
    qt(0.975, df = n - 1L) * se
  } else {
    NA_real_
  }

  lower <- mu - half
  upper <- mu + half

  if (bounded) {
    lower <- max(0, lower)
    upper <- min(1, upper)
  }

  data.frame(
    attempted = attempted,
    available = n,
    missing = attempted - n,
    mean = mu,
    sd = s,
    mcse = se,
    ci_lower = lower,
    ci_upper = upper,
    median = median(v),
    q025 = unname(quantile(v, 0.025)),
    q975 = unname(quantile(v, 0.975))
  )
}

# ============================================================
# 3. Scenario-specific performance
# ============================================================

groups <- split(
  x,
  interaction(
    x$scenario,
    x$method,
    drop = TRUE
  )
)

scenario_results <- do.call(
  rbind,
  lapply(groups, function(z) {

    do.call(
      rbind,
      lapply(metrics, function(metric) {

        cbind(
          data.frame(
            scenario = z$scenario[1],
            simulator = z$simulator[1],
            n = z$n[1],
            prop_de = z$prop_de[1],
            method = as.character(z$method[1]),
            metric = metric
          ),
          mc_summary(
            z[[metric]],
            bounded = metric %in% bounded_metrics
          )
        )
      })
    )
  })
)

rownames(scenario_results) <- NULL

write.csv(
  scenario_results,
  file.path(table_dir, "scenario_performance_MCSE.csv"),
  row.names = FALSE
)

fdr <- subset(
  scenario_results,
  metric == "FDP"
)

fdr$nominal_FDR <- alpha

fdr$FDR_ratio <- fdr$mean / alpha

fdr$FDR_deviation <- fdr$mean - alpha

fdr$interval_relation <- ifelse(
  fdr$ci_lower > alpha,
  "Above nominal",
  ifelse(
    fdr$ci_upper < alpha,
    "Below nominal",
    "Includes nominal"
  )
)

write.csv(
  fdr,
  file.path(table_dir, "scenario_FDR_control.csv"),
  row.names = FALSE
)

# ============================================================
# 4. Replicate-level exceedance and coverage
# ============================================================

coverage <- do.call(
  rbind,
  lapply(groups, function(z) {

    data.frame(
      scenario = z$scenario[1],
      simulator = z$simulator[1],
      n = z$n[1],
      prop_de = z$prop_de[1],
      method = as.character(z$method[1]),
      attempted = nrow(z),
      successful = sum(z$status == "success"),
      failed = sum(z$status != "success"),
      zero_discoveries = sum(z$zero_discoveries),
      proportion_FDP_above_nominal =
        mean(z$FDP > alpha),
      mean_tested_fraction =
        mean(z$genes_tested / z$genes_retained),
      mean_AUROC_available =
        mean(is.finite(z$AUROC))
    )
  })
)

write.csv(
  coverage,
  file.path(table_dir, "scenario_coverage_and_exceedance.csv"),
  row.names = FALSE
)

# ============================================================
# 5. Paired method comparisons
# ============================================================

pairs <- combn(methods, 2, simplify = FALSE)

comparison_metrics <- c(
  "FDP",
  "TPR_conditional",
  "TPR_overall",
  "AUROC"
)

scenarios <- split(x, x$scenario)

paired_results <- do.call(
  rbind,
  lapply(scenarios, function(z) {

    do.call(
      rbind,
      lapply(pairs, function(pair) {

        a <- z[z$method == pair[1], ]
        b <- z[z$method == pair[2], ]

        stopifnot(setequal(a$dataset, b$dataset))

        b <- b[match(a$dataset, b$dataset), ]

        stopifnot(identical(a$dataset, b$dataset))

        do.call(
          rbind,
          lapply(comparison_metrics, function(metric) {

            d <- a[[metric]] - b[[metric]]

            s <- mc_summary(d)

            p <- NA_real_

            if (
              s$available > 1L &&
              is.finite(s$mcse) &&
              s$mcse > 0
            ) {

              p <- 2 * pt(
                -abs(s$mean / s$mcse),
                df = s$available - 1L
              )
            }

            cbind(
              data.frame(
                scenario = z$scenario[1],
                simulator = z$simulator[1],
                n = z$n[1],
                prop_de = z$prop_de[1],
                method_A = pair[1],
                method_B = pair[2],
                metric = metric,
                pvalue = p
              ),
              s
            )
          })
        )
      })
    )
  })
)

rownames(paired_results) <- NULL

paired_results$padj_BH <- ave(
  paired_results$pvalue,
  paired_results$metric,
  FUN = function(p) p.adjust(p, method = "BH")
)

write.csv(
  paired_results,
  file.path(table_dir, "paired_method_comparisons.csv"),
  row.names = FALSE
)

# ============================================================
# 6. Stratified pooled performance and uncertainty
# ============================================================

# Fixed scenario mixture:
# each of the 15 scenarios receives equal weight.
#
# Do not treat between-scenario heterogeneity
# as within-scenario Monte Carlo variation.

pooled <- do.call(
  rbind,
  lapply(methods, function(method) {

    do.call(
      rbind,
      lapply(metrics, function(metric) {

        z <- subset(
          scenario_results,
          method == method & metric == metric
        )

        # Explicit indexing avoids subset name masking.

        z <- scenario_results[
          scenario_results$method == method &
            scenario_results$metric == metric,
          ,
          drop = FALSE
        ]

        stopifnot(nrow(z) == 15L)

        w <- rep(1 / 15, 15)

        complete <- all(
          is.finite(z$mean) &
            is.finite(z$mcse)
        )

        mu <- if (complete) {
          sum(w * z$mean)
        } else {
          NA_real_
        }

        se <- if (complete) {
          sqrt(sum(w^2 * z$mcse^2))
        } else {
          NA_real_
        }

        lower <- mu - qnorm(0.975) * se
        upper <- mu + qnorm(0.975) * se

        if (metric %in% bounded_metrics) {
          lower <- max(0, lower)
          upper <- min(1, upper)
        }

        data.frame(
          method = method,
          metric = metric,
          scenarios = nrow(z),
          available_replicates = sum(z$available),
          mean = mu,
          stratified_mcse = se,
          ci_lower = lower,
          ci_upper = upper
        )
      })
    )
  })
)

write.csv(
  pooled,
  file.path(table_dir, "pooled_stratified_performance.csv"),
  row.names = FALSE
)

# ============================================================
# 7. FDR-power trade-off
# ============================================================

power <- subset(
  scenario_results,
  metric == "TPR_overall"
)

tradeoff <- merge(
  fdr[, c(
    "scenario", "simulator", "n",
    "prop_de", "method",
    "mean", "mcse", "ci_lower", "ci_upper"
  )],
  power[, c(
    "scenario", "method",
    "mean", "mcse", "ci_lower", "ci_upper"
  )],
  by = c("scenario", "method"),
  suffixes = c("_FDR", "_power")
)

tradeoff$pareto_nondominated <- FALSE

for (s in unique(tradeoff$scenario)) {

  i <- which(tradeoff$scenario == s)

  for (j in i) {

    others <- setdiff(i, j)

    dominates <-
      tradeoff$mean_FDR[others] <=
        tradeoff$mean_FDR[j] &
      tradeoff$mean_power[others] >=
        tradeoff$mean_power[j] &
      (
        tradeoff$mean_FDR[others] <
          tradeoff$mean_FDR[j] |
        tradeoff$mean_power[others] >
          tradeoff$mean_power[j]
      )

    tradeoff$pareto_nondominated[j] <-
      !any(dominates)
  }
}

write.csv(
  tradeoff,
  file.path(table_dir, "scenario_FDR_power_tradeoff.csv"),
  row.names = FALSE
)

# ============================================================
# 8. Publication figure configuration
# ============================================================

palette <- c(
  DESeq2 = "#AA3377",
  edgeR_GLM_LRT = "#CC6677",
  edgeR_QL = "#4477AA",
  limma_voom = "#228833"
)

method_labels <- c(
  DESeq2 = "DESeq2",
  edgeR_GLM_LRT = "edgeR GLM-LRT",
  edgeR_QL = "edgeR QL",
  limma_voom = "limma-voom"
)

theme_publication <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    strip.background = element_rect(
      fill = "grey95",
      colour = "grey75"
    )
  )

save_figure <- function(p, name, width = 10, height = 6) {

  ggsave(
    file.path(figure_dir, paste0(name, ".png")),
    plot = p,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(figure_dir, paste0(name, ".pdf")),
    plot = p,
    width = width,
    height = height,
    bg = "white"
  )
}

scenario_plot <- function(metric, title, ylabel) {

  z <- scenario_results[
    scenario_results$metric == metric,
    ,
    drop = FALSE
  ]

  z$DE_fraction <- paste0(
    round(z$prop_de * 100), "% DE"
  )

  z$DE_fraction <- factor(
    z$DE_fraction,
    levels = c("5% DE", "10% DE", "25% DE")
  )

  z$method <- factor(z$method, levels = methods)

  p <- ggplot(
    z,
    aes(
      x = factor(n),
      y = mean,
      colour = method,
      group = method
    )
  ) +
    geom_line(
      position = position_dodge(width = 0.3)
    ) +
    geom_point(
      size = 2,
      position = position_dodge(width = 0.3)
    ) +
    geom_errorbar(
      aes(ymin = ci_lower, ymax = ci_upper),
      width = 0.12,
      position = position_dodge(width = 0.3)
    ) +
    facet_grid(simulator ~ DE_fraction) +
    scale_colour_manual(
      values = palette,
      labels = method_labels
    ) +
    labs(
      title = title,
      subtitle = "50 replicates per scenario; approximate 95% Monte Carlo intervals",
      x = "Samples per group",
      y = ylabel,
      colour = "Method"
    ) +
    theme_publication

  if (metric == "FDP") {
    p <- p + geom_hline(
      yintercept = alpha,
      linetype = "dashed",
      colour = "grey35"
    )
  }

  p
}

# ============================================================
# 9. Publication figures
# ============================================================

save_figure(
  scenario_plot(
    "FDP",
    "Scenario-specific false discovery rate",
    "Mean false discovery proportion"
  ),
  "Figure_01_FDR_MCSE"
)

save_figure(
  scenario_plot(
    "TPR_conditional",
    "Conditional statistical power",
    "Conditional true-positive rate"
  ),
  "Figure_02_conditional_power_MCSE"
)

save_figure(
  scenario_plot(
    "TPR_overall",
    "Overall workflow power",
    "Overall true-positive rate"
  ),
  "Figure_03_overall_power_MCSE"
)

save_figure(
  scenario_plot(
    "AUROC",
    "Differential expression ranking performance",
    "AUROC among genes with available scores"
  ),
  "Figure_04_AUROC_MCSE"
)

# Figure 5: FDP distributions

x$DE_fraction <- factor(
  paste0(round(x$prop_de * 100), "% DE"),
  levels = c("5% DE", "10% DE", "25% DE")
)

p5 <- ggplot(
  x,
  aes(
    x = factor(n),
    y = FDP,
    fill = method
  )
) +
  geom_boxplot(
    outlier.size = 0.5,
    position = position_dodge(width = 0.8)
  ) +
  geom_hline(
    yintercept = alpha,
    linetype = "dashed"
  ) +
  facet_grid(simulator ~ DE_fraction) +
  scale_fill_manual(
    values = palette,
    labels = method_labels
  ) +
  labs(
    title = "Replicate-level false discovery proportions",
    x = "Samples per group",
    y = "Observed FDP",
    fill = "Method"
  ) +
  theme_publication

save_figure(p5, "Figure_05_FDP_distributions")

# Figure 6: Scenario-specific trade-off

tradeoff$DE_fraction <- factor(
  paste0(round(tradeoff$prop_de * 100), "% DE"),
  levels = c("5% DE", "10% DE", "25% DE")
)

p6 <- ggplot(
  tradeoff,
  aes(
    x = mean_FDR,
    y = mean_power,
    colour = method,
    shape = factor(n)
  )
) +
  geom_vline(
    xintercept = alpha,
    linetype = "dashed"
  ) +
  geom_errorbar(
    aes(
      ymin = ci_lower_power,
      ymax = ci_upper_power
    ),
    width = 0
  ) +
  geom_segment(
    aes(
      x = ci_lower_FDR,
      xend = ci_upper_FDR,
      y = mean_power,
      yend = mean_power
    )
  ) +
  geom_point(size = 2.5) +
  facet_grid(simulator ~ DE_fraction) +
  scale_colour_manual(
    values = palette,
    labels = method_labels
  ) +
  labs(
    title = "Scenario-specific FDR-power trade-off",
    x = "Estimated FDR",
    y = "Overall workflow power",
    colour = "Method",
    shape = "Samples/group"
  ) +
  theme_publication

save_figure(p6, "Figure_06_FDR_power_tradeoff")

# Figure 7: Filtering-associated loss
# One record per dataset prevents fourfold duplication.

unique_datasets <- x[!duplicated(x$dataset), ]

p7 <- ggplot(
  unique_datasets,
  aes(
    x = factor(n),
    y = filtering_loss
  )
) +
  geom_boxplot(fill = "#4477AA") +
  facet_grid(simulator ~ DE_fraction) +
  labs(
    title = "Filtering-associated loss of injected DE genes",
    x = "Samples per group",
    y = "Fraction of injected DE genes removed"
  ) +
  theme_publication

save_figure(p7, "Figure_07_filtering_loss")

# Figure 8: Computational runtime

p8 <- ggplot(
  x,
  aes(
    x = method,
    y = elapsed_seconds,
    fill = method
  )
) +
  geom_boxplot(outlier.size = 0.5) +
  scale_y_log10() +
  facet_wrap(~ simulator) +
  scale_fill_manual(values = palette) +
  scale_x_discrete(labels = method_labels) +
  labs(
    title = "Computational runtime by method",
    x = NULL,
    y = "Runtime in seconds (log scale)"
  ) +
  theme_publication +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 25,
      hjust = 1
    )
  )

save_figure(p8, "Figure_08_computational_runtime")

# ============================================================
# 10. Final validation and provenance
# ============================================================

stopifnot(
  nrow(scenario_results) == 15L * 4L * length(metrics),
  nrow(fdr) == 60L,
  nrow(paired_results) ==
    15L * 6L * length(comparison_metrics),
  nrow(tradeoff) == 60L,
  nrow(pooled) == 4L * length(metrics)
)

write.csv(
  data.frame(
    file = c(input, manifest_path),
    md5 = unname(
      tools::md5sum(c(input, manifest_path))
    )
  ),
  file.path(table_dir, "input_checksums.csv"),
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
    "Production datasets: 750",
    "Method evaluations: 3000",
    "Scenarios: 15",
    "Replicates per scenario: 50",
    "Nominal FDR: 0.05",
    "FDR estimated as mean replicate FDP",
    "Scenario intervals: approximate Student-t intervals",
    "Bounded metric intervals clipped to [0,1]",
    "Quantiles describe replicate distributions, not MC confidence intervals",
    "Pooled estimates: equally weighted fixed scenario mixture",
    "Pooled MCSE: stratified within-scenario uncertainty",
    "Paired comparisons matched by dataset identifier",
    "Paired p-values adjusted by BH within each metric",
    "Paired tests are exploratory simulation comparisons",
    "FDP exceedance frequency is not the FDR",
    "AUROC conditional on available raw p-values",
    "Pareto classifications use point estimates only",
    "Original HPC and independent local results remain separate"
  ),
  file.path(table_dir, "evaluation_parameters.txt")
)

cat("\n===== POOLED FDR =====\n")

print(
  pooled[pooled$metric == "FDP", ],
  row.names = FALSE
)

cat("\n===== POOLED OVERALL POWER =====\n")

print(
  pooled[pooled$metric == "TPR_overall", ],
  row.names = FALSE
)

cat("\n===== SCENARIO FDR INTERVAL CLASSIFICATION =====\n")

print(
  table(fdr$method, fdr$interval_relation)
)

cat("\n===== OUTPUT VALIDATION =====\n")

cat("Scenario metric summaries:", nrow(scenario_results), "\n")
cat("Scenario FDR summaries:", nrow(fdr), "\n")
cat("Paired comparisons:", nrow(paired_results), "\n")
cat("Pooled metric summaries:", nrow(pooled), "\n")

cat("\nTables:", table_dir, "\n")
cat("Figures:", figure_dir, "\n")

cat("\n===== SCRIPT 25 COMPLETED =====\n")
