#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 14, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 27b_S2_batch_adjusted_sensitivity.R
# === BINF-6430 ACADEMIC HEADER END ===

options(stringsAsFactors = FALSE, warn = 1)

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  BLIS_NUM_THREADS = "1"
)

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(BiocParallel)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(scales)
})

# ============================================================
# 1. Configuration
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

mode <- if (length(args) >= 1) args[1] else "smoke"

workers <- if (length(args) >= 2) {
  as.integer(args[2])
} else {
  2L
}

stopifnot(
  mode %in% c("smoke", "production"),
  !is.na(workers),
  workers >= 1L,
  workers <= 4L
)

alpha <- 0.05

methods <- c(
  "DESeq2",
  "edgeR_GLM_LRT",
  "edgeR_QL",
  "limma_voom"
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

root <- "tables/reviewer_validation"

manifest_path <- file.path(
  root,
  "simulation_generation/production/simulation_manifest.csv"
)

original_path <- file.path(
  root,
  "simulation_benchmark/production/replicate_metrics.csv"
)

diagnostic_path <- file.path(
  root,
  "simulation_realism/production/dataset_realism_diagnostics.csv"
)

script_path <- "scripts/27b_S2_batch_adjusted_sensitivity.R"

table_dir <- file.path(
  root, "S2_batch_sensitivity", mode
)

figure_dir <- file.path(
  "figures/reviewer_validation/S2_batch_sensitivity",
  mode
)

checkpoint_dir <- file.path(
  "data/processed/reviewer_validation/S2_batch_sensitivity",
  mode, "checkpoints"
)

for (d in c(table_dir, figure_dir, checkpoint_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

md5 <- function(path) {
  unname(tools::md5sum(path))
}

script_md5 <- md5(script_path)

packages <- c(
  "DESeq2", "edgeR", "limma",
  "BiocParallel", "statmod",
  "ggplot2", "dplyr", "tidyr",
  "patchwork", "scales"
)

versions <- setNames(
  vapply(
    packages,
    function(p) as.character(packageVersion(p)),
    character(1)
  ),
  packages
)

BiocParallel::register(
  BiocParallel::SerialParam()
)

write_table <- function(x, name) {

  destination <- file.path(table_dir, name)

  temporary <- tempfile(
    pattern = ".tmp_",
    tmpdir = table_dir
  )

  write.csv(
    x, temporary,
    row.names = FALSE,
    na = ""
  )

  if (!file.rename(temporary, destination)) {
    stop("Cannot save table: ", destination)
  }
}

cat("====================================================\n")
cat("S2 BATCH-ADJUSTED SENSITIVITY ANALYSIS\n")
cat("Mode:", mode, "\n")
cat("Workers:", workers, "\n")
cat("Nominal FDR:", alpha, "\n")
cat("====================================================\n")

# ============================================================
# 2. Input validation
# ============================================================

manifest <- read.csv(manifest_path) %>%
  filter(simulator == "S2")

original <- read.csv(original_path) %>%
  filter(simulator == "S2")

diagnostics <- read.csv(diagnostic_path) %>%
  filter(simulator == "S2")

stopifnot(
  nrow(manifest) == 300L,
  nrow(original) == 1200L,
  nrow(diagnostics) == 300L,
  !anyDuplicated(manifest$dataset),
  !anyDuplicated(diagnostics$dataset),
  !anyDuplicated(original[, c("dataset", "method")]),
  all(manifest$status %in% c("generated", "reused")),
  all(original$status == "success"),
  all(original$cutoff == alpha),
  all(file.exists(manifest$file)),
  setequal(original$method, methods),
  setequal(manifest$dataset, original$dataset),
  setequal(manifest$dataset, diagnostics$dataset),
  all(table(original$dataset) == 4L)
)

scenario_inventory <- manifest %>%
  count(n, prop_de, name = "datasets")

stopifnot(
  nrow(scenario_inventory) == 6L,
  all(scenario_inventory$datasets == 50L)
)

# ============================================================
# 3. Independent design audit
# ============================================================

audit_dataset <- function(i) {

  m <- manifest[i, ]

  if (!identical(md5(m$file), as.character(m$md5))) {
    stop("Input checksum mismatch: ", m$dataset)
  }

  x <- readRDS(m$file)

  stopifnot(
    identical(
      as.character(x$metadata$dataset),
      as.character(m$dataset)
    ),
    identical(colnames(x$counts), rownames(x$pheno)),
    identical(rownames(x$counts), as.character(x$truth$gene)),
    !anyDuplicated(x$truth$gene),
    !anyNA(x$truth$is_de),
    all(is.finite(x$counts)),
    all(x$counts >= 0),
    all(x$counts == floor(x$counts)),
    ncol(x$counts) == 2L * m$n
  )

  pheno <- x$pheno

  pheno$group <- factor(
    pheno$group,
    levels = c("Control", "Treatment")
  )

  pheno$batch <- droplevels(factor(pheno$batch))

  stopifnot(
    !anyNA(pheno$group),
    !anyNA(pheno$batch),
    all(table(pheno$group) == m$n)
  )

  # A one-level batch factor cannot be used in contrasts.
  # Such a dataset needs no batch adjustment.

  if (nlevels(pheno$batch) < 2L) {

    X <- model.matrix(~ group, data = pheno)

    full_rank <- TRUE

    eligibility <- "single_batch_no_adjustment"

  } else {

    X <- model.matrix(
      ~ batch + group,
      data = pheno
    )

    full_rank <- qr(X)$rank == ncol(X)

    residual_df <- nrow(X) - qr(X)$rank

    eligibility <- if (!full_rank) {
      "rank_deficient"
    } else if (residual_df < 1L) {
      "no_residual_df"
    } else {
      "eligible"
    }
  }

  allocation <- table(pheno$batch, pheno$group)

  allocation_prop <- sweep(
    allocation, 2, colSums(allocation), "/"
  )

  batch_tv <- 0.5 * sum(
    abs(allocation_prop[, 1] - allocation_prop[, 2])
  )

  data.frame(
    dataset = m$dataset,
    n = m$n,
    prop_de = m$prop_de,
    replicate = m$replicate,
    file = m$file,
    input_md5 = m$md5,
    samples = nrow(pheno),
    batches = nlevels(pheno$batch),
    design_columns = ncol(X),
    design_rank = qr(X)$rank,
    residual_df = nrow(X) - qr(X)$rank,
    full_rank = full_rank,
    condition_number = if (full_rank) {
      kappa(X, exact = TRUE)
    } else {
      Inf
    },
    batch_total_variation = batch_tv,
    eligibility = eligibility
  )
}

cat("\nAuditing all 300 S2 designs...\n")

design_audit <- bind_rows(
  lapply(seq_len(nrow(manifest)), audit_dataset)
)

comparison <- design_audit %>%
  left_join(
    diagnostics %>%
      select(
        dataset,
        batch_design_full_rank,
        previous_batch_tv = batch_total_variation
      ),
    by = "dataset"
  )

stopifnot(
  all(
    comparison$full_rank ==
      comparison$batch_design_full_rank
  ),
  all(
    abs(
      comparison$batch_total_variation -
        comparison$previous_batch_tv
    ) < 1e-8
  )
)

write_table(
  design_audit,
  "S2_design_audit.csv"
)

design_summary <- design_audit %>%
  count(
    n, prop_de, eligibility,
    name = "datasets"
  )

write_table(
  design_summary,
  "S2_design_eligibility_summary.csv"
)

excluded <- design_audit %>%
  filter(eligibility != "eligible")

write_table(
  excluded,
  "excluded_S2_datasets.csv"
)

eligible <- design_audit %>%
  filter(eligibility == "eligible")

cat("\n===== DESIGN ELIGIBILITY =====\n")
print(table(design_audit$eligibility))

cat("\nResidual degrees of freedom:\n")
print(table(eligible$residual_df))

cat("\nEligible datasets:", nrow(eligible), "\n")

# Smoke test: first eligible replicate from each scenario.

selected <- if (mode == "smoke") {

  eligible %>%
    arrange(replicate) %>%
    group_by(n, prop_de) %>%
    slice_head(n = 1) %>%
    ungroup()

} else {
  eligible
}

stopifnot(nrow(selected) > 0L)

cat("Selected datasets:", nrow(selected), "\n")
cat("Planned evaluations:", nrow(selected) * 4L, "\n")

# ============================================================
# 4. Standardized differential expression results
# ============================================================

standardize <- function(gene, log2FC, pvalue, padj) {

  data.frame(
    gene = as.character(gene),
    log2FC = as.numeric(log2FC),
    pvalue = as.numeric(pvalue),
    padj = as.numeric(padj)
  )
}

normalize_edger <- function(y) {

  if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
    edgeR::normLibSizes(y, method = "TMM")
  } else {
    edgeR::calcNormFactors(y, method = "TMM")
  }
}

run_method <- function(method, counts, pheno, X) {

  coefficient <- match(
    "groupTreatment", colnames(X)
  )

  stopifnot(!is.na(coefficient))

  if (method == "DESeq2") {

    dds <- DESeq2::DESeqDataSetFromMatrix(
      countData = counts,
      colData = pheno,
      design = ~ batch + group
    )

    dds <- DESeq2::DESeq(
      dds,
      quiet = TRUE,
      parallel = FALSE
    )

    res <- DESeq2::results(
      dds,
      contrast = c(
        "group", "Treatment", "Control"
      ),
      alpha = alpha,
      independentFiltering = TRUE
    )

    return(
      standardize(
        rownames(res),
        res$log2FoldChange,
        res$pvalue,
        res$padj
      )
    )
  }

  y <- edgeR::DGEList(counts = counts)

  y <- normalize_edger(y)

  if (method == "edgeR_GLM_LRT") {

    y <- edgeR::estimateDisp(y, X)

    fit <- edgeR::glmFit(y, X)

    test <- edgeR::glmLRT(
      fit, coef = coefficient
    )

    z <- edgeR::topTags(
      test,
      n = Inf,
      sort.by = "none",
      adjust.method = "BH"
    )$table

    return(
      standardize(
        rownames(z),
        z$logFC,
        z$PValue,
        z$FDR
      )
    )
  }

  if (method == "edgeR_QL") {

    y <- edgeR::estimateDisp(y, X)

    fit <- edgeR::glmQLFit(y, X)

    test <- edgeR::glmQLFTest(
      fit, coef = coefficient
    )

    z <- edgeR::topTags(
      test,
      n = Inf,
      sort.by = "none",
      adjust.method = "BH"
    )$table

    return(
      standardize(
        rownames(z),
        z$logFC,
        z$PValue,
        z$FDR
      )
    )
  }

  if (method == "limma_voom") {

    v <- limma::voom(
      y, X, plot = FALSE
    )

    fit <- limma::lmFit(v, X)

    fit <- limma::eBayes(fit)

    z <- limma::topTable(
      fit,
      coef = coefficient,
      number = Inf,
      sort.by = "none",
      adjust.method = "BH"
    )

    return(
      standardize(
        rownames(z),
        z$logFC,
        z$P.Value,
        z$adj.P.Val
      )
    )
  }

  stop("Unsupported method: ", method)
}

# ============================================================
# 5. Evaluation metrics
# ============================================================

safe_ratio <- function(a, b) {
  if (b > 0) a / b else NA_real_
}

calculate_auc <- function(pvalue, truth) {

  valid <- is.finite(pvalue) & !is.na(truth)

  pvalue <- pvalue[valid]
  truth <- truth[valid]

  n_pos <- sum(truth)
  n_neg <- sum(!truth)

  if (n_pos == 0L || n_neg == 0L) {
    return(NA_real_)
  }

  score <- -log10(
    pmax(pvalue, .Machine$double.xmin)
  )

  ranks <- rank(score, ties.method = "average")

  (
    sum(ranks[truth]) -
      n_pos * (n_pos + 1) / 2
  ) / (n_pos * n_neg)
}

evaluate <- function(res, truth_all, retained_genes) {

  stopifnot(
    !anyDuplicated(res$gene),
    setequal(res$gene, retained_genes)
  )

  truth <- truth_all[
    match(res$gene, truth_all$gene),
    ,
    drop = FALSE
  ]

  stopifnot(
    identical(as.character(truth$gene), res$gene),
    !anyNA(truth$is_de),
    all(
      is.na(res$pvalue) |
        (res$pvalue >= 0 & res$pvalue <= 1)
    ),
    all(
      is.na(res$padj) |
        (res$padj >= 0 & res$padj <= 1)
    )
  )

  is_de <- as.logical(truth$is_de)

  tested <- is.finite(res$pvalue)

  eligible_gene <- is.finite(res$padj)

  called <- eligible_gene & res$padj <= alpha

  TP <- sum(called & is_de)
  FP <- sum(called & !is_de)

  DE_injected <- sum(truth_all$is_de)
  DE_retained <- sum(is_de)

  calls <- sum(called)

  data.frame(
    genes_generated = nrow(truth_all),
    genes_retained = nrow(truth),
    DE_injected = DE_injected,
    DE_retained = DE_retained,
    DE_removed = DE_injected - DE_retained,
    genes_tested = sum(tested),
    genes_eligible = sum(eligible_gene),
    unavailable_pvalues = sum(!tested),
    unavailable_padj = sum(!eligible_gene),
    calls = calls,
    TP = TP,
    FP = FP,
    FDP = if (calls == 0L) 0 else FP / calls,
    TPR_conditional = safe_ratio(TP, DE_retained),
    TPR_overall = safe_ratio(TP, DE_injected),
    filtering_loss = safe_ratio(
      DE_injected - DE_retained,
      DE_injected
    ),
    precision = safe_ratio(TP, calls),
    FPR_conditional = safe_ratio(
      FP, sum(!is_de)
    ),
    AUROC = calculate_auc(
      res$pvalue, is_de
    ),
    zero_discoveries = calls == 0L
  )
}

# ============================================================
# 6. Checkpoint recovery and per-dataset processing
# ============================================================

checkpoint_valid <- function(z, m) {

  is.list(z) &&
    identical(z$dataset, as.character(m$dataset)) &&
    identical(z$input_md5, as.character(m$input_md5)) &&
    identical(z$script_md5, script_md5) &&
    identical(z$versions, versions) &&
    identical(z$R_version, R.version.string) &&
    identical(z$alpha, alpha) &&
    is.data.frame(z$metrics) &&
    nrow(z$metrics) == 4L &&
    setequal(z$metrics$method, methods) &&
    all(z$metrics$status == "success")
}

process_dataset <- function(i) {

  m <- selected[i, ]

  path <- file.path(
    checkpoint_dir,
    paste0(m$dataset, "_adjusted.rds")
  )

  if (file.exists(path)) {

    previous <- tryCatch(
      readRDS(path),
      error = function(e) NULL
    )

    if (checkpoint_valid(previous, m)) {

      return(list(
        metrics = previous$metrics,
        reused = TRUE
      ))
    }
  }

  stopifnot(
    identical(md5(m$file), as.character(m$input_md5))
  )

  x <- readRDS(m$file)

  pheno <- x$pheno

  pheno$group <- factor(
    pheno$group,
    levels = c("Control", "Treatment")
  )

  pheno$batch <- droplevels(factor(pheno$batch))

  X <- model.matrix(
    ~ batch + group,
    data = pheno
  )

  stopifnot(
    qr(X)$rank == ncol(X),
    nrow(X) - qr(X)$rank >= 1L
  )

  keep <- rowSums(x$counts) >= 10

  counts <- x$counts[keep, , drop = FALSE]

  stopifnot(
    nrow(counts) > 0L,
    all(colSums(counts) > 0)
  )

  reference <- original %>%
    filter(dataset == m$dataset)

  stopifnot(
    nrow(reference) == 4L,
    all(reference$genes_retained == nrow(counts)),
    all(
      reference$DE_injected ==
        sum(x$truth$is_de)
    ),
    all(
      reference$DE_retained ==
        sum(x$truth$is_de[keep])
    )
  )

  metric_list <- list()
  gene_results <- list()

  for (method in methods) {

    warning_messages <- character()

    start <- proc.time()[["elapsed"]]

    outcome <- tryCatch(

      withCallingHandlers({

        result <- run_method(
          method, counts, pheno, X
        )

        evaluation <- evaluate(
          result,
          x$truth,
          rownames(counts)
        )

        list(
          result = result,
          evaluation = evaluation,
          status = "success",
          error = ""
        )

      }, warning = function(w) {

        warning_messages <<- c(
          warning_messages,
          conditionMessage(w)
        )

        invokeRestart("muffleWarning")
      }),

      error = function(e) {

        list(
          result = NULL,
          evaluation = NULL,
          status = "failed",
          error = conditionMessage(e)
        )
      }
    )

    elapsed <- proc.time()[["elapsed"]] - start

    base <- data.frame(
      dataset = m$dataset,
      simulator = "S2",
      n = m$n,
      prop_de = m$prop_de,
      replicate = m$replicate,
      method = method,
      model = "batch_adjusted",
      cutoff = alpha,
      residual_df = m$residual_df,
      batch_total_variation = m$batch_total_variation,
      condition_number = m$condition_number,
      status = outcome$status,
      elapsed_seconds = elapsed,
      warnings = paste(
        unique(warning_messages),
        collapse = " | "
      ),
      error = outcome$error
    )

    if (outcome$status == "success") {
      metric_list[[method]] <- bind_cols(
        base,
        outcome$evaluation
      )
    } else {
      na_metrics <- data.frame(
        genes_generated = NA_integer_,
        genes_retained = NA_integer_,
        DE_injected = NA_integer_,
        DE_retained = NA_integer_,
        DE_removed = NA_integer_,
        genes_tested = NA_integer_,
        genes_eligible = NA_integer_,
        unavailable_pvalues = NA_integer_,
        unavailable_padj = NA_integer_,
        calls = NA_integer_,
        TP = NA_integer_,
        FP = NA_integer_,
        FDP = NA_real_,
        TPR_conditional = NA_real_,
        TPR_overall = NA_real_,
        filtering_loss = NA_real_,
        precision = NA_real_,
        FPR_conditional = NA_real_,
        AUROC = NA_real_,
        zero_discoveries = NA
      )
      metric_list[[method]] <- bind_cols(
        base,
        na_metrics
      )
    }

    gene_results[method] <- list(outcome$result)
  }

  result <- list(
    dataset = as.character(m$dataset),
    input_md5 = as.character(m$input_md5),
    script_md5 = script_md5,
    versions = versions,
    R_version = R.version.string,
    alpha = alpha,
    design = X,
    metrics = bind_rows(metric_list),
    gene_results = gene_results
  )

  temporary <- tempfile(
    pattern = ".checkpoint_",
    tmpdir = checkpoint_dir
  )

  saveRDS(result, temporary, compress = TRUE)

  if (!file.rename(temporary, path)) {
    stop("Checkpoint save failed: ", path)
  }

  list(
    metrics = result$metrics,
    reused = FALSE
  )
}

# ============================================================
# 7. Parallel execution
# ============================================================

results <- vector("list", nrow(selected))

batches <- split(
  seq_len(nrow(selected)),
  ceiling(seq_len(nrow(selected)) / workers)
)

completed <- 0L
reused <- 0L

for (indices in batches) {

  z <- if (workers == 1L) {

    lapply(indices, process_dataset)

  } else {

    parallel::mclapply(
      indices,
      process_dataset,
      mc.cores = min(workers, length(indices)),
      mc.preschedule = FALSE,
      mc.set.seed = FALSE
    )
  }

  for (j in seq_along(z)) {

    if (
      inherits(z[[j]], "try-error") ||
      !is.list(z[[j]]) ||
      is.null(z[[j]]$metrics)
    ) {
      stop(
        "Dataset-level failure: ",
        selected$dataset[indices[j]],
        ". Previous checkpoints preserved."
      )
    }

    results[[indices[j]]] <- z[[j]]$metrics

    reused <- reused + as.integer(z[[j]]$reused)
  }

  completed <- completed + length(indices)

  partial <- bind_rows(
    results[seq_len(completed)]
  )

  write_table(
    partial,
    "adjusted_replicate_metrics_partial.csv"
  )

  cat(
    sprintf(
      "[%d/%d] datasets; successful=%d; failed=%d; reused=%d\n",
      completed,
      nrow(selected),
      sum(partial$status == "success"),
      sum(partial$status == "failed"),
      reused
    )
  )

  invisible(gc())
}

adjusted <- bind_rows(results)

stopifnot(
  nrow(adjusted) == nrow(selected) * 4L,
  !anyDuplicated(adjusted[, c("dataset", "method")])
)

write_table(
  adjusted,
  "adjusted_replicate_metrics.csv"
)

failures <- adjusted %>%
  filter(status != "success")

write_table(
  failures,
  "failed_adjusted_evaluations.csv"
)

if (nrow(failures) > 0L) {

  stop(
    nrow(failures),
    " adjusted evaluations failed. ",
    "Review failures and rerun before paired inference."
  )
}

# ============================================================
# 8. Paired evaluation
# ============================================================

paired <- adjusted %>%
  inner_join(
    original %>%
      select(
        dataset, method,
        FDP_unadjusted = FDP,
        TPR_overall_unadjusted = TPR_overall,
        TPR_conditional_unadjusted = TPR_conditional,
        AUROC_unadjusted = AUROC,
        calls_unadjusted = calls,
        TP_unadjusted = TP,
        FP_unadjusted = FP,
        runtime_unadjusted = elapsed_seconds
      ),
    by = c("dataset", "method")
  ) %>%
  rename(
    FDP_adjusted = FDP,
    TPR_overall_adjusted = TPR_overall,
    TPR_conditional_adjusted = TPR_conditional,
    AUROC_adjusted = AUROC
  ) %>%
  mutate(
    delta_FDP =
      FDP_adjusted - FDP_unadjusted,
    delta_TPR_overall =
      TPR_overall_adjusted - TPR_overall_unadjusted,
    delta_TPR_conditional =
      TPR_conditional_adjusted -
        TPR_conditional_unadjusted,
    delta_AUROC =
      AUROC_adjusted - AUROC_unadjusted
  )

stopifnot(
  nrow(paired) == nrow(adjusted),
  all(is.finite(paired$delta_FDP)),
  all(is.finite(paired$delta_TPR_overall))
)

write_table(
  paired,
  "paired_adjusted_unadjusted_metrics.csv"
)

# ============================================================
# 9. Monte Carlo summaries
# ============================================================

mc_stats <- function(x, lower = -1, upper = 1) {

  x <- x[is.finite(x)]

  N <- length(x)

  if (N == 0L) {

    return(data.frame(
      available = 0L,
      mean = NA_real_,
      sd = NA_real_,
      mcse = NA_real_,
      ci_lower = NA_real_,
      ci_upper = NA_real_
    ))
  }

  mu <- mean(x)

  sigma <- if (N > 1L) sd(x) else NA_real_

  se <- sigma / sqrt(N)

  margin <- if (N > 1L) {
    qt(0.975, df = N - 1L) * se
  } else {
    NA_real_
  }

  data.frame(
    available = N,
    mean = mu,
    sd = sigma,
    mcse = se,
    ci_lower = max(lower, mu - margin),
    ci_upper = min(upper, mu + margin)
  )
}

delta_metrics <- c(
  "delta_FDP",
  "delta_TPR_overall",
  "delta_TPR_conditional",
  "delta_AUROC"
)

delta_summary <- paired %>%
  select(
    n, prop_de, method,
    all_of(delta_metrics)
  ) %>%
  pivot_longer(
    all_of(delta_metrics),
    names_to = "metric",
    values_to = "difference"
  ) %>%
  group_by(n, prop_de, method, metric) %>%
  group_modify(~ mc_stats(.x$difference)) %>%
  ungroup()

write_table(
  delta_summary,
  "scenario_paired_differences_MCSE.csv"
)

performance_long <- paired %>%
  select(
    dataset, n, prop_de, method,
    FDP_adjusted, FDP_unadjusted,
    TPR_overall_adjusted, TPR_overall_unadjusted,
    TPR_conditional_adjusted, TPR_conditional_unadjusted,
    AUROC_adjusted, AUROC_unadjusted
  ) %>%
  pivot_longer(
    cols = -c(dataset, n, prop_de, method),
    names_to = c("metric", "model"),
    names_pattern = "(.*)_(adjusted|unadjusted)$",
    values_to = "value"
  )

performance_summary <- performance_long %>%
  group_by(n, prop_de, method, metric, model) %>%
  group_modify(~ mc_stats(.x$value, 0, 1)) %>%
  ungroup()

write_table(
  performance_summary,
  "scenario_model_performance_MCSE.csv"
)

# Equal weighting across the six eligible S2 scenarios.
# This differs from pooling all eligible replicates directly.

pooled <- delta_summary %>%
  group_by(method, metric) %>%
  group_modify(~ {

    z <- .x

    complete <- (
      nrow(z) == 6L &&
      all(is.finite(z$mean)) &&
      all(is.finite(z$mcse))
    )

    mu <- if (
      nrow(z) == 6L &&
      all(is.finite(z$mean))
    ) mean(z$mean) else NA_real_

    se <- if (complete) {
      sqrt(sum(z$mcse^2)) / 6
    } else {
      NA_real_
    }

    data.frame(
      scenarios = nrow(z),
      paired_datasets = sum(z$available),
      mean_difference = mu,
      stratified_mcse = se,
      ci_lower = if (is.finite(se) && is.finite(mu)) {
        max(-1, mu - 1.96 * se)
      } else {
        NA_real_
      },
      ci_upper = if (is.finite(se) && is.finite(mu)) {
        min(1, mu + 1.96 * se)
      } else {
        NA_real_
      }
    )
  }) %>%
  ungroup()

write_table(
  pooled,
  "pooled_equal_scenario_paired_differences.csv"
)

# ============================================================
# 10. Extreme FDP events
# ============================================================

thresholds <- c(0.25, 0.50, 0.75)

extreme_long <- bind_rows(
  lapply(thresholds, function(threshold) {

    paired %>%
      transmute(
        dataset, n, prop_de, method,
        threshold = threshold,
        before = FDP_unadjusted > threshold,
        after = FDP_adjusted > threshold,
        difference =
          as.integer(after) - as.integer(before)
      )
  })
)

extreme_summary <- extreme_long %>%
  group_by(n, prop_de, method, threshold) %>%
  summarise(
    datasets = n(),
    before_events = sum(before),
    after_events = sum(after),
    resolved_events = sum(before & !after),
    new_events = sum(!before & after),
    persistent_events = sum(before & after),
    before_rate = mean(before),
    after_rate = mean(after),
    rate_difference = mean(difference),
    .groups = "drop"
  )

write_table(
  extreme_summary,
  "extreme_FDP_paired_events.csv"
)

extreme_uncertainty <- extreme_long %>%
  group_by(n, prop_de, method, threshold) %>%
  group_modify(~ mc_stats(.x$difference)) %>%
  ungroup()

write_table(
  extreme_uncertainty,
  "extreme_FDP_rate_difference_MCSE.csv"
)

shared_events <- paired %>%
  group_by(dataset, n, prop_de) %>%
  summarise(
    methods_before = sum(FDP_unadjusted > 0.50),
    methods_after = sum(FDP_adjusted > 0.50),
    maximum_before = max(FDP_unadjusted),
    maximum_after = max(FDP_adjusted),
    .groups = "drop"
  )

write_table(
  shared_events,
  "shared_extreme_FDP_paired_datasets.csv"
)

# ============================================================
# 11. Exploratory associations
# ============================================================

safe_spearman <- function(x, y) {

  valid <- is.finite(x) & is.finite(y)

  x <- x[valid]
  y <- y[valid]

  if (
    length(x) < 3L ||
    sd(x) == 0 ||
    sd(y) == 0
  ) return(NA_real_)

  suppressWarnings(
    cor(x, y, method = "spearman")
  )
}

associations <- paired %>%
  group_by(n, prop_de, method) %>%
  summarise(
    datasets = n(),
    rho_batch_TV_delta_FDP = safe_spearman(
      batch_total_variation,
      delta_FDP
    ),
    rho_condition_number_delta_FDP = safe_spearman(
      condition_number,
      delta_FDP
    ),
    rho_residual_df_delta_TPR = safe_spearman(
      residual_df,
      delta_TPR_overall
    ),
    .groups = "drop"
  )

write_table(
  associations,
  "exploratory_adjustment_associations.csv"
)

# ============================================================
# 12. Publication-quality figures
# ============================================================

pub_theme <- theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

label_scenarios <- function(x) {

  x %>%
    mutate(
      DE = factor(
        paste0(round(prop_de * 100), "% DE"),
        levels = c("5% DE", "10% DE", "25% DE")
      ),
      sample_size = factor(n, levels = c(3, 5)),
      method = factor(method, levels = methods)
    )
}

method_scale <- scale_color_manual(
  values = method_colors,
  labels = method_labels
)

method_fill <- scale_fill_manual(
  values = method_colors,
  labels = method_labels
)

save_plot <- function(p, name, width = 12, height = 8) {

  ggsave(
    file.path(figure_dir, paste0(name, ".pdf")),
    p, width = width, height = height,
    device = "pdf", bg = "white"
  )

  ggsave(
    file.path(figure_dir, paste0(name, ".png")),
    p, width = width, height = height,
    dpi = 300, bg = "white"
  )
}

# Figure 1: Design eligibility

p1 <- design_summary %>%
  mutate(
    DE = factor(
      paste0(round(prop_de * 100), "% DE"),
      levels = c("5% DE", "10% DE", "25% DE")
    )
  ) %>%
  ggplot(
    aes(factor(n), datasets, fill = eligibility)
  ) +
  geom_col() +
  facet_wrap(~ DE) +
  labs(
    title = "S2 batch-adjusted design eligibility",
    x = "Samples per group",
    y = "Datasets",
    fill = "Eligibility"
  ) +
  pub_theme

save_plot(p1, "Figure_01_design_eligibility")

# Figure 2: Model-specific FDR

model_plot <- function(metric_name, title, y_label) {

  z <- performance_summary %>%
    filter(metric == metric_name) %>%
    label_scenarios()

  p <- ggplot(
    z,
    aes(
      sample_size, mean,
      color = method,
      shape = model,
      group = interaction(method, model)
    )
  ) +
    geom_point(
      position = position_dodge(width = 0.65),
      size = 2.5
    ) +
    facet_wrap(~ DE) +
    method_scale +
    scale_y_continuous(labels = label_percent()) +
    labs(
      title = title,
      x = "Samples per group",
      y = y_label,
      color = "Method",
      shape = "Model"
    ) +
    pub_theme

  if (mode == "production") {

    p <- p + geom_errorbar(
      aes(ymin = ci_lower, ymax = ci_upper),
      position = position_dodge(width = 0.65),
      width = 0.1
    )
  }

  p
}

p2 <- model_plot(
  "FDP",
  "Empirical FDR before and after batch adjustment",
  "Mean FDP"
) +
  geom_hline(
    yintercept = alpha,
    linetype = 2
  )

save_plot(p2, "Figure_02_FDR_comparison")

# Figure 3: Paired FDP differences

p3 <- paired %>%
  label_scenarios() %>%
  ggplot(
    aes(sample_size, delta_FDP, fill = method)
  ) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(outlier.size = 0.6) +
  facet_wrap(~ DE) +
  method_fill +
  scale_y_continuous(labels = label_percent()) +
  labs(
    title = "Paired changes in realized FDP",
    subtitle = "Negative values indicate reduced FDP",
    x = "Samples per group",
    y = "Adjusted minus unadjusted FDP",
    fill = "Method"
  ) +
  pub_theme

save_plot(p3, "Figure_03_paired_FDP_differences")

# Figure 4: Overall statistical power

p4 <- model_plot(
  "TPR_overall",
  "Overall power before and after batch adjustment",
  "Overall TPR"
)

save_plot(p4, "Figure_04_power_comparison")

# Figure 5: Extreme FDP frequency

p5 <- extreme_summary %>%
  label_scenarios() %>%
  pivot_longer(
    c(before_rate, after_rate),
    names_to = "model",
    values_to = "rate"
  ) %>%
  mutate(
    threshold_label = paste0(
      "FDP > ", round(threshold * 100), "%"
    )
  ) %>%
  ggplot(
    aes(
      sample_size, rate,
      color = method,
      shape = model,
      group = interaction(method, model)
    )
  ) +
  geom_point(
    position = position_dodge(width = 0.65),
    size = 2
  ) +
  facet_grid(threshold_label ~ DE) +
  method_scale +
  scale_y_continuous(labels = label_percent()) +
  labs(
    title = "Extreme FDP exceedance frequencies",
    x = "Samples per group",
    y = "Fraction of paired datasets",
    color = "Method",
    shape = "Model"
  ) +
  pub_theme

save_plot(p5, "Figure_05_extreme_FDP", 13, 10)

# Figure 6: FDR-power trade-off

tradeoff <- performance_summary %>%
  filter(metric %in% c("FDP", "TPR_overall")) %>%
  select(n, prop_de, method, model, metric, mean) %>%
  pivot_wider(
    names_from = metric,
    values_from = mean
  ) %>%
  label_scenarios()

p6 <- ggplot(
  tradeoff,
  aes(
    FDP, TPR_overall,
    color = method,
    shape = model
  )
) +
  geom_vline(xintercept = alpha, linetype = 2) +
  geom_line(
    aes(group = method),
    linewidth = 0.5,
    alpha = 0.6
  ) +
  geom_point(size = 3) +
  facet_grid(sample_size ~ DE) +
  method_scale +
  scale_x_continuous(labels = label_percent()) +
  scale_y_continuous(labels = label_percent()) +
  labs(
    title = "FDR-power trade-off after batch adjustment",
    x = "Empirical FDR",
    y = "Overall power",
    color = "Method",
    shape = "Model"
  ) +
  pub_theme

save_plot(p6, "Figure_06_FDR_power_tradeoff")

# Figure 7: Batch imbalance and paired FDP changes

p7 <- paired %>%
  label_scenarios() %>%
  ggplot(
    aes(
      batch_total_variation,
      delta_FDP,
      color = sample_size
    )
  ) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(alpha = 0.65, size = 1.8) +
  facet_wrap(~ method, labeller = as_labeller(method_labels)) +
  scale_y_continuous(labels = label_percent()) +
  labs(
    title = "Batch imbalance and changes in FDP",
    subtitle = "Exploratory associations; not causal estimates",
    x = "Batch total variation",
    y = "Adjusted minus unadjusted FDP",
    color = "Samples/group"
  ) +
  pub_theme

save_plot(p7, "Figure_07_batch_imbalance")

# Figure 8: Computational and design diagnostics

runtime_data <- paired %>%
  select(
    method,
    adjusted = elapsed_seconds,
    unadjusted = runtime_unadjusted
  ) %>%
  pivot_longer(
    -method,
    names_to = "model",
    values_to = "seconds"
  ) %>%
  filter(seconds > 0)

p8a <- ggplot(
  runtime_data,
  aes(method, seconds, fill = model)
) +
  geom_boxplot(outlier.size = 0.5) +
  scale_y_log10() +
  scale_x_discrete(labels = method_labels) +
  labs(
    title = "Model runtime",
    x = NULL,
    y = "Seconds (log scale)",
    fill = "Model"
  ) +
  pub_theme

p8b <- eligible %>%
  ggplot(
    aes(factor(residual_df), fill = factor(n))
  ) +
  geom_bar(position = "dodge") +
  labs(
    title = "Adjusted residual degrees of freedom",
    x = "Residual degrees of freedom",
    y = "Eligible datasets",
    fill = "Samples/group"
  ) +
  pub_theme

p8 <- p8a + p8b +
  plot_annotation(tag_levels = "A")

save_plot(
  p8,
  "Figure_08_computational_diagnostics"
)

# ============================================================
# 13. Provenance and final reporting
# ============================================================

inputs <- c(
  manifest_path,
  original_path,
  diagnostic_path,
  script_path
)

write_table(
  data.frame(
    file = inputs,
    md5 = unname(tools::md5sum(inputs))
  ),
  "input_checksums.csv"
)

write_table(
  data.frame(
    package = names(versions),
    version = unname(versions)
  ),
  "package_versions.csv"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(table_dir, "sessionInfo.txt")
)

writeLines(
  c(
    paste("mode =", mode),
    paste("workers =", workers),
    paste("alpha =", alpha),
    "model = ~ batch + group",
    "common_filter = rowSums(counts) >= 10",
    "primary_endpoint = adjusted FDP minus unadjusted FDP",
    "pooled_weights = equal across six eligible scenarios",
    "AUROC = finite raw-p-value universe",
    "rank_deficient_designs = excluded and reported",
    "truth = injected differential expression",
    "smoke_results = computational validation only",
    "checkpoint_reuse = compatible successful checkpoints"
  ),
  file.path(table_dir, "analysis_parameters.txt")
)

audit_summary <- data.frame(
  metric = c(
    "S2_datasets_audited",
    "eligible_datasets",
    "rank_deficient_datasets",
    "other_excluded_datasets",
    "selected_datasets",
    "attempted_adjusted_evaluations",
    "successful_adjusted_evaluations",
    "failed_adjusted_evaluations",
    "reused_dataset_checkpoints",
    "zero_discovery_evaluations",
    "evaluations_with_warnings",
    "paired_datasets_any_FDP_gt_050_before",
    "paired_datasets_any_FDP_gt_050_after",
    "paired_datasets_all_FDP_gt_050_before",
    "paired_datasets_all_FDP_gt_050_after"
  ),
  value = c(
    nrow(design_audit),
    nrow(eligible),
    sum(design_audit$eligibility == "rank_deficient"),
    sum(
      !design_audit$eligibility %in%
        c("eligible", "rank_deficient")
    ),
    nrow(selected),
    nrow(adjusted),
    sum(adjusted$status == "success"),
    sum(adjusted$status == "failed"),
    reused,
    sum(adjusted$zero_discoveries),
    sum(nzchar(adjusted$warnings)),
    sum(shared_events$methods_before > 0),
    sum(shared_events$methods_after > 0),
    sum(shared_events$methods_before == 4),
    sum(shared_events$methods_after == 4)
  )
)

write_table(
  audit_summary,
  "S2_batch_sensitivity_audit_summary.csv"
)

cat("\n===== FINAL S2 SENSITIVITY AUDIT =====\n")
print(audit_summary, row.names = FALSE)

cat("\n===== POOLED PAIRED DIFFERENCES =====\n")
print(pooled, n = Inf, width = Inf)

cat("\n===== SCENARIO PERFORMANCE =====\n")

print(
  performance_summary %>%
    filter(metric %in% c("FDP", "TPR_overall")),
  n = Inf,
  width = Inf
)

cat("\nTables:", table_dir, "\n")
cat("Figures:", figure_dir, "\n")
cat("Checkpoints:", checkpoint_dir, "\n")

cat("\n===== SCRIPT 27B COMPLETED =====\n")

if (mode == "smoke") {
  cat("SMOKE TEST ONLY: Do not interpret as production evidence.\n")
}
