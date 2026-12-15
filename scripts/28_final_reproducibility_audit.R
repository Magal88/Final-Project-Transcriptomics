#!/usr/bin/env Rscript

# ============================================================
# BINF-6430: Transcriptomics
# Final Group Research Project
# Northeastern University
# Authors: Magali Eisik and Md Tariqul Islam
# Semester: Fall 2026
# Date: December 14, 2026
#
# Script 28: Independent Reproducibility Audit
#
# Repository:
# https://github.com/mtariqi/Final-Project-Transcriptomics
#
# Purpose:
# Independently validate existing simulation datasets,
# gene-level benchmark results, experimental designs,
# Monte Carlo estimates and computational provenance.
#
# No differential expression models are refitted.
#
# Numerical convention correction:
# Scripts 24 and 27B both calculate AUROC using
# -log10(pmax(pvalue, .Machine$double.xmin)).
#
# Script 25 uses qnorm(0.975) for pooled intervals.
# Script 27B uses the rounded multiplier 1.96.
#
# Audit tolerance remains unchanged at 1e-9.
# Original production results remain unchanged.
# ============================================================

options(stringsAsFactors = FALSE)

cat("\n===== SCRIPT 28: FINAL REPRODUCIBILITY AUDIT =====\n")

start_time <- Sys.time()

alpha <- 0.05
tol <- 1e-9

methods <- c(
  "DESeq2",
  "edgeR_GLM_LRT",
  "edgeR_QL",
  "limma_voom"
)

root <- "data/processed/reviewer_validation/simulation_v2"
tables <- "tables/reviewer_validation"

out <- file.path(tables, "final_audit")
report_dir <- "reports/reviewer_validation"

dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Utility functions
# ============================================================

read_table <- function(path) {

  if (!file.exists(path)) {
    stop("Missing required input: ", path)
  }

  read.csv(path, check.names = FALSE)
}

write_table <- function(x, filename) {

  write.csv(
    x,
    file.path(out, filename),
    row.names = FALSE,
    na = ""
  )
}

md5 <- function(path) {

  if (!file.exists(path)) {
    stop("Missing file: ", path)
  }

  unname(tools::md5sum(path))
}

equal_numeric <- function(x, y) {

  isTRUE(all.equal(
    as.numeric(x),
    as.numeric(y),
    tolerance = tol,
    check.attributes = FALSE
  ))
}

audit_records <- list()

record_check <- function(
    section,
    item,
    passed,
    details = "",
    severity = "required") {

  audit_records[[length(audit_records) + 1L]] <<-
    data.frame(
      section = section,
      item = item,
      status = if (isTRUE(passed)) "PASS" else "FAIL",
      severity = severity,
      details = as.character(details)
    )
}

safe_check <- function(section, item, expr) {

  tryCatch({

    force(expr)

    record_check(section, item, TRUE)

    TRUE

  }, error = function(e) {

    record_check(
      section,
      item,
      FALSE,
      conditionMessage(e)
    )

    FALSE
  })
}

# ============================================================
# 2. Load production results
# ============================================================

manifest <- read_table(file.path(
  tables,
  "simulation_generation/production/simulation_manifest.csv"
))

original <- read_table(file.path(
  tables,
  "simulation_benchmark/production/replicate_metrics.csv"
))

s2_dir <- file.path(
  tables,
  "S2_batch_sensitivity/production"
)

adjusted <- read_table(file.path(
  s2_dir,
  "adjusted_replicate_metrics.csv"
))

paired <- read_table(file.path(
  s2_dir,
  "paired_adjusted_unadjusted_metrics.csv"
))

design_audit <- read_table(file.path(
  s2_dir,
  "S2_design_audit.csv"
))

pooled_adjusted <- read_table(file.path(
  s2_dir,
  "pooled_equal_scenario_paired_differences.csv"
))

pooled_original <- read_table(file.path(
  tables,
  "monte_carlo/production/pooled_stratified_performance.csv"
))

# ============================================================
# 3. Validate production coverage
# ============================================================

cat("\n[1/8] Checking production coverage...\n")

safe_check("coverage", "Simulation manifest", {

  stopifnot(
    nrow(manifest) == 750L,
    !anyDuplicated(manifest$dataset),
    !anyDuplicated(manifest$seed),
    sum(manifest$simulator == "S1") == 450L,
    sum(manifest$simulator == "S2") == 300L,
    all(manifest$status %in% c("generated", "reused")),
    all(file.exists(manifest$file))
  )

  scenario_counts <- with(
    manifest,
    table(simulator, n, prop_de)
  )

  stopifnot(
    sum(scenario_counts > 0) == 15L,
    all(scenario_counts[scenario_counts > 0] == 50L)
  )
})

safe_check("coverage", "Original benchmark", {

  stopifnot(
    nrow(original) == 3000L,
    all(original$status == "success"),
    all(original$cutoff == alpha),
    !anyDuplicated(original[, c("dataset", "method")]),
    setequal(original$dataset, manifest$dataset),
    setequal(original$method, methods),
    all(table(original$dataset) == 4L)
  )
})

safe_check("coverage", "Batch-adjusted benchmark", {

  stopifnot(
    nrow(adjusted) == 1152L,
    nrow(paired) == 1152L,
    length(unique(adjusted$dataset)) == 288L,
    all(adjusted$status == "success"),
    all(adjusted$cutoff == alpha),
    !anyDuplicated(adjusted[, c("dataset", "method")]),
    !anyDuplicated(paired[, c("dataset", "method")]),
    all(table(adjusted$dataset) == 4L),
    setequal(adjusted$method, methods)
  )
})

safe_check("coverage", "S2 eligibility", {

  stopifnot(
    nrow(design_audit) == 300L,
    !anyDuplicated(design_audit$dataset),
    sum(design_audit$eligibility == "eligible") == 288L,
    sum(design_audit$eligibility == "rank_deficient") == 12L,
    setequal(
      adjusted$dataset,
      design_audit$dataset[
        design_audit$eligibility == "eligible"
      ]
    )
  )
})

# ============================================================
# 4. Independently calculate gene-level metrics
# ============================================================

calculate_metrics <- function(res, truth, retained) {

  stopifnot(
    !anyDuplicated(res$gene),
    setequal(res$gene, truth$gene[retained])
  )

  idx <- match(res$gene, truth$gene)

  stopifnot(!anyNA(idx))

  is_de <- truth$is_de[idx]

  called <- is.finite(res$padj) &
    res$padj <= alpha

  tp <- sum(called & is_de)
  fp <- sum(called & !is_de)

  calls <- tp + fp

  de_total <- sum(truth$is_de)
  de_retained <- sum(truth$is_de & retained)

  stopifnot(
    de_total > 0,
    de_retained > 0
  )

  # AUROC using the Mann-Whitney rank statistic.
  # Smaller raw p-values indicate stronger DE evidence.

  valid <- is.finite(res$pvalue)

  # Match the numerical AUROC convention used
  # by both Scripts 24 and 27B.
  score <- -log10(
    pmax(
      res$pvalue[valid],
      .Machine$double.xmin
    )
  )
  label <- is_de[valid]

  n_pos <- sum(label)
  n_neg <- sum(!label)

  auc <- if (n_pos > 0 && n_neg > 0) {

    ranks <- rank(score, ties.method = "average")

    (
      sum(ranks[label]) -
        n_pos * (n_pos + 1) / 2
    ) / (n_pos * n_neg)

  } else {

    NA_real_
  }

  c(
    genes_generated = nrow(truth),
    genes_retained = sum(retained),
    DE_injected = de_total,
    DE_retained = de_retained,
    DE_removed = de_total - de_retained,
    calls = calls,
    TP = tp,
    FP = fp,
    FDP = fp / max(calls, 1),
    TPR_conditional = tp / de_retained,
    TPR_overall = tp / de_total,
    filtering_loss =
      (de_total - de_retained) / de_total,
    AUROC = auc
  )
}

# ============================================================
# 5. Validate benchmark checkpoints
# ============================================================

original_checkpoint_dir <- file.path(
  root,
  "production/benchmark_results"
)

adjusted_checkpoint_dir <- file.path(
  "data/processed/reviewer_validation",
  "S2_batch_sensitivity/production/checkpoints"
)

metric_records <- list()
simulation_records <- list()
design_records <- list()
provenance_records <- list()

audit_checkpoint <- function(
    path,
    spec,
    x,
    retained,
    published,
    model_name) {

  cp <- readRDS(path)

  stopifnot(
    identical(cp$dataset, spec$dataset),
    identical(
      as.character(cp$input_md5),
      as.character(spec$md5)
    ),
    equal_numeric(cp$alpha, alpha),
    setequal(names(cp$gene_results), methods),
    nrow(cp$metrics) == 4L,
    all(cp$metrics$status == "success"),
    setequal(cp$metrics$method, methods),
    !anyDuplicated(cp$metrics$method)
  )

  script_path <- if (model_name == "unadjusted") {

    "scripts/24_benchmark_local_simulations.R"

  } else {

    "scripts/27b_S2_batch_adjusted_sensitivity.R"
  }

  script_match <- identical(
    as.character(cp$script_md5),
    md5(script_path)
  )

  provenance_records[[length(provenance_records) + 1L]] <<-
    data.frame(
      dataset = spec$dataset,
      model = model_name,
      checkpoint = path,
      checkpoint_md5 = md5(path),
      input_md5 = as.character(cp$input_md5),
      recorded_script_md5 =
        paste(cp$script_md5, collapse = ";"),
      current_script_md5 = md5(script_path),
      script_match = script_match,
      R_version =
        paste(cp$R_version, collapse = ";"),
      package_versions = paste(
        names(cp$versions),
        unlist(cp$versions),
        sep = "=",
        collapse = ";"
      )
    )

  # Script checksum mismatches are not silently ignored.
  # They must be investigated before final release.

  if (!script_match) {

    record_check(
      "provenance",
      paste(spec$dataset, model_name),
      FALSE,
      "Checkpoint script checksum differs from current script"
    )
  }

  for (method in methods) {

    res <- cp$gene_results[[method]]

    calculated <- calculate_metrics(
      res,
      x$truth,
      retained
    )

    old <- published[
      published$dataset == spec$dataset &
        published$method == method,
      ,
      drop = FALSE
    ]

    checkpoint_row <- cp$metrics[
      cp$metrics$method == method,
      ,
      drop = FALSE
    ]

    stopifnot(
      nrow(old) == 1L,
      nrow(checkpoint_row) == 1L,
      all(names(calculated) %in% names(old)),
      all(names(calculated) %in% names(checkpoint_row))
    )

    for (metric in names(calculated)) {

      actual <- calculated[[metric]]
      expected <- old[[metric]]
      checkpoint_value <- checkpoint_row[[metric]]

      passed <-
        equal_numeric(actual, expected) &&
        equal_numeric(actual, checkpoint_value)

      metric_records[[length(metric_records) + 1L]] <<-
        data.frame(
          dataset = spec$dataset,
          model = model_name,
          method = method,
          metric = metric,
          recalculated = actual,
          published = expected,
          checkpoint = checkpoint_value,
          passed = passed
        )
    }
  }

  invisible(TRUE)
}

# ============================================================
# 6. Audit all simulation datasets
# ============================================================

cat("\n[2/8] Auditing datasets and gene-level checkpoints...\n")

for (i in seq_len(nrow(manifest))) {

  spec <- manifest[i, , drop = FALSE]

  safe_check("dataset", spec$dataset, {

    actual_md5 <- md5(spec$file)

    stopifnot(
      identical(
        actual_md5,
        as.character(spec$md5)
      )
    )

    x <- readRDS(spec$file)

    stopifnot(
      identical(x$metadata$dataset, spec$dataset),
      equal_numeric(x$metadata$seed, spec$seed),
      identical(rownames(x$counts), x$truth$gene),
      identical(colnames(x$counts), rownames(x$pheno)),
      !anyDuplicated(x$truth$gene),
      !anyNA(x$truth$is_de),
      all(is.finite(x$counts)),
      all(x$counts >= 0),
      all(x$counts == floor(x$counts))
    )

    group <- factor(
      x$pheno$group,
      levels = c("Control", "Treatment")
    )

    stopifnot(
      !anyNA(group),
      all(table(group) == spec$n)
    )

    retained <- rowSums(x$counts) >= 10

    stopifnot(
      nrow(x$counts) == spec$genes_generated,
      sum(x$truth$is_de) == spec$DE_injected,
      sum(retained) == spec$genes_after_analysis_filter,
      sum(retained & x$truth$is_de) ==
        spec$DE_after_analysis_filter
    )

    simulation_records[[length(simulation_records) + 1L]] <-
      data.frame(
        dataset = spec$dataset,
        simulator = spec$simulator,
        n = spec$n,
        prop_de = spec$prop_de,
        seed = spec$seed,
        genes_generated = nrow(x$counts),
        genes_retained = sum(retained),
        DE_injected = sum(x$truth$is_de),
        expected_md5 = spec$md5,
        observed_md5 = actual_md5,
        passed = TRUE
      )

    original_path <- file.path(
      original_checkpoint_dir,
      paste0(spec$dataset, "_benchmark.rds")
    )

    audit_checkpoint(
      original_path,
      spec,
      x,
      retained,
      original,
      "unadjusted"
    )

    if (spec$simulator == "S2") {

      batch <- factor(x$pheno$batch)

      stopifnot(!anyNA(batch))

      design <- if (nlevels(batch) > 1L) {

        model.matrix(~ batch + group)

      } else {

        model.matrix(~ group)
      }

      design_rank <- qr(design)$rank
      residual_df <- nrow(design) - design_rank

      eligibility <- if (nlevels(batch) < 2L) {

        "single_batch_no_adjustment"

      } else if (design_rank < ncol(design)) {

        "rank_deficient"

      } else if (residual_df <= 0L) {

        "no_residual_df"

      } else {

        "eligible"
      }

      batch_tab <- table(batch, group)
      proportions <- prop.table(batch_tab, margin = 2)

      batch_tv <- sum(
        abs(proportions[, 1] - proportions[, 2])
      ) / 2

      previous <- design_audit[
        design_audit$dataset == spec$dataset,
        ,
        drop = FALSE
      ]

      stopifnot(
        nrow(previous) == 1L,
        identical(
          eligibility,
          as.character(previous$eligibility)
        ),
        equal_numeric(
          batch_tv,
          previous$batch_total_variation
        )
      )

      design_records[[length(design_records) + 1L]] <-
        data.frame(
          dataset = spec$dataset,
          n = spec$n,
          prop_de = spec$prop_de,
          batches = nlevels(batch),
          rank = design_rank,
          columns = ncol(design),
          residual_df = residual_df,
          batch_total_variation = batch_tv,
          eligibility = eligibility
        )

      if (eligibility == "eligible") {

        adjusted_path <- file.path(
          adjusted_checkpoint_dir,
          paste0(spec$dataset, "_adjusted.rds")
        )

        audit_checkpoint(
          adjusted_path,
          spec,
          x,
          retained,
          adjusted,
          "batch_adjusted"
        )
      }
    }
  })

  if (i %% 25L == 0L || i == nrow(manifest)) {

    cat(sprintf(
      "Audited %d / %d datasets\n",
      i,
      nrow(manifest)
    ))

    invisible(gc())
  }
}

bind_records <- function(x) {

  if (length(x) == 0L) {
    return(data.frame())
  }

  do.call(rbind, x)
}

simulation_integrity <- bind_records(simulation_records)
metric_audit <- bind_records(metric_records)
design_integrity <- bind_records(design_records)
provenance <- bind_records(provenance_records)

write_table(
  simulation_integrity,
  "simulation_integrity.csv"
)

write_table(
  metric_audit,
  "metric_recalculation_audit.csv"
)

write_table(
  design_integrity,
  "experimental_design_audit.csv"
)

write_table(
  provenance,
  "provenance_audit.csv"
)

# ============================================================
# 7. Validate complete metric reconstruction
# ============================================================

cat("\n[3/8] Checking reconstructed metrics...\n")

safe_check("metrics", "Complete gene-level reconstruction", {

  stopifnot(
    nrow(simulation_integrity) == 750L,
    nrow(design_integrity) == 300L,
    nrow(provenance) == 1038L,
    nrow(metric_audit) == 4152L * 13L,
    all(metric_audit$passed),
    sum(design_integrity$eligibility ==
          "rank_deficient") == 12L
  )
})

# ============================================================
# 8. Validate paired metric differences
# ============================================================

cat("\n[4/8] Checking paired comparisons...\n")

safe_check("paired", "Paired differences", {

  key <- function(x) {
    paste(x$dataset, x$method, sep = "::")
  }

  idx_original <- match(key(paired), key(original))
  idx_adjusted <- match(key(paired), key(adjusted))

  stopifnot(
    !anyNA(idx_original),
    !anyNA(idx_adjusted)
  )

  for (metric in c(
    "FDP",
    "TPR_overall",
    "TPR_conditional",
    "AUROC"
  )) {

    before <- original[[metric]][idx_original]
    after <- adjusted[[metric]][idx_adjusted]

    stopifnot(
      equal_numeric(
        paired[[paste0(metric, "_unadjusted")]],
        before
      ),
      equal_numeric(
        paired[[paste0(metric, "_adjusted")]],
        after
      ),
      equal_numeric(
        paired[[paste0("delta_", metric)]],
        after - before
      )
    )
  }
})

# ============================================================
# 9. Recalculate pooled Monte Carlo estimates
# ============================================================

cat("\n[5/8] Recalculating Monte Carlo uncertainty...\n")

stratified_estimate <- function(
    values,
    strata,
    lower_bound,
    upper_bound,
    critical_value = qnorm(0.975)) {

  groups <- split(values, strata, drop = TRUE)

  groups <- lapply(
    groups,
    function(v) v[is.finite(v)]
  )

  stopifnot(all(lengths(groups) >= 2L))

  scenario_means <- vapply(
    groups,
    mean,
    numeric(1)
  )

  scenario_mcse <- vapply(
    groups,
    function(v) sd(v) / sqrt(length(v)),
    numeric(1)
  )

  k <- length(groups)

  estimate <- mean(scenario_means)

  mcse <- sqrt(
    sum(scenario_mcse^2) / k^2
  )

  c(
    scenarios = k,
    mean = estimate,
    mcse = mcse,
    ci_lower = max(
      lower_bound,
      estimate - critical_value * mcse
    ),
    ci_upper = min(
      upper_bound,
      estimate + critical_value * mcse
    )
  )
}

mc_records <- list()

for (i in seq_len(nrow(pooled_adjusted))) {

  old <- pooled_adjusted[i, , drop = FALSE]

  safe_check(
    "monte_carlo_adjusted",
    paste(old$method, old$metric),
    {

      sub <- paired[
        paired$method == old$method,
        ,
        drop = FALSE
      ]

      strata <- interaction(
        sub$n,
        sub$prop_de,
        drop = TRUE
      )

      est <- stratified_estimate(
        sub[[old$metric]],
        strata,
        -1,
        1,
        critical_value = 1.96
      )

      expected <- c(
        old$mean_difference,
        old$stratified_mcse,
        old$ci_lower,
        old$ci_upper
      )

      passed <- equal_numeric(
        est[c("mean", "mcse", "ci_lower", "ci_upper")],
        expected
      )

      mc_records[[length(mc_records) + 1L]] <-
        data.frame(
          analysis = "S2_batch_adjusted",
          method = old$method,
          metric = old$metric,
          scenarios = est[["scenarios"]],
          recalculated_mean = est[["mean"]],
          published_mean = old$mean_difference,
          recalculated_mcse = est[["mcse"]],
          published_mcse = old$stratified_mcse,
          ci_lower = est[["ci_lower"]],
          ci_upper = est[["ci_upper"]],
          passed = passed
        )

      stopifnot(
        est[["scenarios"]] == 6L,
        nrow(sub) == 288L,
        passed
      )
    }
  )
}

# Original benchmark: audit bounded performance metrics.
# Runtime and discovery-count intervals are not bounded [0,1].

bounded_metrics <- c(
  "FDP",
  "TPR_conditional",
  "TPR_overall",
  "AUROC",
  "filtering_loss",
  "precision",
  "FPR_conditional"
)

for (i in seq_len(nrow(pooled_original))) {

  old <- pooled_original[i, , drop = FALSE]

  if (!old$metric %in% bounded_metrics) next

  safe_check(
    "monte_carlo_original",
    paste(old$method, old$metric),
    {

      sub <- original[
        original$method == old$method,
        ,
        drop = FALSE
      ]

      strata <- interaction(
        sub$simulator,
        sub$n,
        sub$prop_de,
        drop = TRUE
      )

      est <- stratified_estimate(
        sub[[old$metric]],
        strata,
        0,
        1
      )

      expected <- c(
        old$mean,
        old$stratified_mcse,
        old$ci_lower,
        old$ci_upper
      )

      passed <- equal_numeric(
        est[c("mean", "mcse", "ci_lower", "ci_upper")],
        expected
      )

      mc_records[[length(mc_records) + 1L]] <-
        data.frame(
          analysis = "original_benchmark",
          method = old$method,
          metric = old$metric,
          scenarios = est[["scenarios"]],
          recalculated_mean = est[["mean"]],
          published_mean = old$mean,
          recalculated_mcse = est[["mcse"]],
          published_mcse = old$stratified_mcse,
          ci_lower = est[["ci_lower"]],
          ci_upper = est[["ci_upper"]],
          passed = passed
        )

      stopifnot(
        est[["scenarios"]] == 15L,
        passed
      )
    }
  )
}

mc_audit <- bind_records(mc_records)

write_table(
  mc_audit,
  "monte_carlo_recalculation_audit.csv"
)

safe_check("monte_carlo", "Complete pooled audit", {

  stopifnot(
    nrow(pooled_adjusted) == 16L,
    nrow(mc_audit) == 44L,
    all(mc_audit$passed)
  )
})

# ============================================================
# 10. Independently validate extreme FDP events
# ============================================================

cat("\n[6/8] Checking extreme FDP events...\n")

extreme_records <- list()

safe_check("extreme_FDP", "Original and paired events", {

  original_s2 <- original[
    original$simulator == "S2",
    ,
    drop = FALSE
  ]

  original_s1 <- original[
    original$simulator == "S1",
    ,
    drop = FALSE
  ]

  original_any <- tapply(
    original_s2$FDP > 0.50,
    original_s2$dataset,
    any
  )

  original_all <- tapply(
    original_s2$FDP > 0.50,
    original_s2$dataset,
    all
  )

  before <- tapply(
    paired$FDP_unadjusted > 0.50,
    paired$dataset,
    any
  )

  after <- tapply(
    paired$FDP_adjusted > 0.50,
    paired$dataset,
    any
  )

  after <- after[names(before)]

  all_before <- tapply(
    paired$FDP_unadjusted > 0.50,
    paired$dataset,
    all
  )

  all_after <- tapply(
    paired$FDP_adjusted > 0.50,
    paired$dataset,
    all
  )

  excluded <- design_integrity$dataset[
    design_integrity$eligibility == "rank_deficient"
  ]

  observed <- c(
    S1_datasets_any_extreme =
      length(unique(
        original_s1$dataset[original_s1$FDP > 0.50]
      )),
    S2_datasets_any_extreme = sum(original_any),
    S2_datasets_all_extreme = sum(original_all),
    excluded_datasets_any_extreme =
      sum(original_any[excluded]),
    paired_any_before = sum(before),
    paired_any_after = sum(after),
    paired_all_before = sum(all_before),
    paired_all_after = sum(all_after),
    resolved = sum(before & !after),
    new = sum(!before & after),
    persistent = sum(before & after),
    neither = sum(!before & !after),
    method_events_before =
      sum(paired$FDP_unadjusted > 0.50),
    method_events_after =
      sum(paired$FDP_adjusted > 0.50)
  )

  expected <- c(
    0, 22, 11, 12,
    10, 9, 5, 2,
    7, 6, 3, 272,
    31, 17
  )

  extreme_records[[1L]] <- data.frame(
    metric = names(observed),
    observed = as.numeric(observed),
    expected = expected,
    passed = as.numeric(observed) == expected
  )

  stopifnot(
    length(before) == 288L,
    !anyNA(after),
    equal_numeric(observed, expected)
  )
})

extreme_audit <- bind_records(extreme_records)

write_table(
  extreme_audit,
  "extreme_FDP_recalculation_audit.csv"
)

# ============================================================
# 11. Publication output inventory
# ============================================================

cat("\n[7/8] Auditing publication files...\n")

main_figures <- list.files(
  "figures/publication/main",
  pattern = "\\.(pdf|png)$",
  full.names = TRUE
)

sensitivity_figures <- list.files(
  "figures/reviewer_validation/S2_batch_sensitivity/production",
  pattern = "\\.(pdf|png)$",
  full.names = TRUE
)

publication_tables <- list.files(
  "tables/publication",
  full.names = TRUE
)

publication_files <- unique(c(
  main_figures,
  sensitivity_figures,
  publication_tables,
  "reports/publication/figure_captions.md",
  "reports/publication/publication_results_summary.md"
))

publication_audit <- data.frame(
  file = publication_files,
  exists = file.exists(publication_files),
  bytes = file.info(publication_files)$size,
  md5 = unname(tools::md5sum(publication_files))
)

publication_audit$passed <-
  publication_audit$exists &
  !is.na(publication_audit$bytes) &
  publication_audit$bytes > 0 &
  !is.na(publication_audit$md5)

write_table(
  publication_audit,
  "publication_file_audit.csv"
)

safe_check("publication", "Required publication files", {

  stopifnot(
    sum(grepl("\\.pdf$", main_figures)) == 6L,
    sum(grepl("\\.png$", main_figures)) == 6L,
    sum(grepl("\\.pdf$", sensitivity_figures)) == 8L,
    sum(grepl("\\.png$", sensitivity_figures)) == 8L,
    all(publication_audit$passed)
  )
})

# ============================================================
# 12. Warning and failure inventory
# ============================================================

warning_count <- function(x) {

  if (!"warnings" %in% names(x)) {
    return(NA_integer_)
  }

  sum(
    !is.na(x$warnings) &
      nzchar(trimws(as.character(x$warnings)))
  )
}

warning_summary <- data.frame(
  model = c("unadjusted", "batch_adjusted"),
  evaluations = c(nrow(original), nrow(adjusted)),
  failed = c(
    sum(original$status != "success"),
    sum(adjusted$status != "success")
  ),
  evaluations_with_warnings = c(
    warning_count(original),
    warning_count(adjusted)
  )
)

write_table(
  warning_summary,
  "warning_summary.csv"
)

# ============================================================
# 13. Final audit summary
# ============================================================

cat("\n[8/8] Generating final audit report...\n")

checks <- bind_records(audit_records)

failed_checks <- checks[
  checks$status == "FAIL",
  ,
  drop = FALSE
]

required_failures <- sum(
  failed_checks$severity == "required"
)

elapsed <- as.numeric(
  difftime(Sys.time(), start_time, units = "secs")
)

final_status <- if (required_failures == 0L) {
  "PASS"
} else {
  "FAIL"
}

summary_table <- data.frame(
  metric = c(
    "audit_status",
    "simulation_datasets",
    "original_evaluations",
    "adjusted_evaluations",
    "total_evaluations",
    "checkpoints_audited",
    "gene_level_metric_checks",
    "gene_level_metric_failures",
    "pooled_MC_estimates_audited",
    "rank_deficient_designs",
    "publication_files_audited",
    "required_failed_checks",
    "elapsed_seconds"
  ),
  value = c(
    final_status,
    nrow(simulation_integrity),
    nrow(original),
    nrow(adjusted),
    nrow(original) + nrow(adjusted),
    nrow(provenance),
    nrow(metric_audit),
    sum(!metric_audit$passed),
    nrow(mc_audit),
    sum(design_integrity$eligibility ==
          "rank_deficient"),
    nrow(publication_audit),
    required_failures,
    round(elapsed, 2)
  )
)

write_table(checks, "all_checks.csv")
write_table(failed_checks, "failed_checks.csv")
write_table(summary_table, "audit_summary.csv")

write_table(
  provenance[provenance$model == "unadjusted", ],
  "benchmark_checkpoint_integrity.csv"
)

write_table(
  provenance[provenance$model == "batch_adjusted", ],
  "batch_adjustment_integrity.csv"
)

writeLines(
  sub("[[:blank:]]+$", "", capture.output(sessionInfo())),
  file.path(out, "sessionInfo.txt")
)

report <- c(
  "# Final Reproducibility Audit",
  "",
  "**Course:** BINF-6430 Transcriptomics",
  "",
  "**Authors:** Magali Eisik and Md Tariqul Islam",
  "",
  "**Institution:** Northeastern University",
  "",
  paste("**Audit status:**", final_status),
  "",
  "## Computational coverage",
  "",
  paste("- Simulation datasets:", nrow(simulation_integrity)),
  paste("- Original evaluations:", nrow(original)),
  paste("- Adjusted evaluations:", nrow(adjusted)),
  paste("- Total evaluations:", nrow(original) + nrow(adjusted)),
  paste("- Checkpoints audited:", nrow(provenance)),
  paste("- Gene-level metric checks:", nrow(metric_audit)),
  paste("- Failed metric checks:", sum(!metric_audit$passed)),
  paste("- Pooled Monte Carlo estimates:", nrow(mc_audit)),
  paste("- Required audit failures:", required_failures),
  paste("- Runtime in seconds:", round(elapsed, 2)),
  "",
  "## Audit scope",
  "",
  paste(
    "Existing simulation inputs and stored gene-level",
    "results were independently checked without refitting",
    "differential expression models."
  ),
  "",
  paste(
    "The audit verifies internal computational consistency",
    "and does not constitute independent biological validation."
  ),
  "",
  "## Limitations",
  "",
  paste(
    "- Empirical simulation truth is defined by injected",
    "differential expression labels."
  ),
  paste(
    "- Monte Carlo uncertainty is conditional on the",
    "reference data and simulation procedure."
  ),
  paste(
    "- Publication files were inventoried and hashed;",
    "visual quality requires separate inspection."
  ),
  paste(
    "- Checkpoint script checksums were compared against",
    "the current analysis scripts."
  ),
  paste(
    "- Recorded package versions are inventoried;",
    "a clean-environment rerun was not performed."
  ),
  "",
  "## Detailed audit tables",
  "",
  "`tables/reviewer_validation/final_audit/`"
)

writeLines(
  report,
  file.path(
    report_dir,
    "FINAL_REPRODUCIBILITY_AUDIT.md"
  )
)

cat("\n===== FINAL AUDIT SUMMARY =====\n")

print(summary_table, row.names = FALSE)

cat("\n===== WARNING SUMMARY =====\n")

print(warning_summary, row.names = FALSE)

if (required_failures > 0L) {

  cat("\n===== FAILED CHECKS =====\n")

  print(failed_checks, row.names = FALSE)

  stop("Final audit failed. Review failed_checks.csv.")
}

cat("\n===== SCRIPT 28 COMPLETED =====\n")
cat("FINAL REPRODUCIBILITY AUDIT: PASS\n")

