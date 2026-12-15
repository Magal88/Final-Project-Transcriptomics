#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 24_benchmark_local_simulations.R
# === BINF-6430 ACADEMIC HEADER END ===

options(stringsAsFactors = FALSE, warn = 1)

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(BiocParallel)
})

BiocParallel::register(
  BiocParallel::SerialParam(),
  default = TRUE
)

# ============================================================
# 1. Configuration
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

mode <- if (length(args) >= 1L) args[1] else "pilot"

workers <- if (length(args) >= 2L) {
  as.integer(args[2])
} else {
  2L
}

limit <- if (length(args) >= 3L) {
  as.integer(args[3])
} else {
  Inf
}

stopifnot(
  mode %in% c("pilot", "production"),
  !is.na(workers),
  workers >= 1L,
  workers <= 4L,
  !is.na(limit),
  limit >= 1
)

alpha <- 0.05

methods <- c(
  "DESeq2",
  "edgeR_GLM_LRT",
  "edgeR_QL",
  "limma_voom"
)

root <- "data/processed/reviewer_validation/simulation_v2"

manifest_path <- file.path(
  "tables/reviewer_validation/simulation_generation",
  mode,
  "simulation_manifest.csv"
)

output_dir <- file.path(root, mode, "benchmark_results")

table_dir <- file.path(
  "tables/reviewer_validation/simulation_benchmark",
  mode
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(manifest_path))

manifest <- read.csv(manifest_path)

stopifnot(
  !anyDuplicated(manifest$dataset),
  all(manifest$status %in% c(
    "generated",
    "checkpoint_reused"
  )),
  nrow(manifest) ==
    if (mode == "pilot") 75L else 750L
)

manifest <- manifest[
  seq_len(min(nrow(manifest), limit)),
  ,
  drop = FALSE
]

script_hash <- unname(tools::md5sum(
  "scripts/24_benchmark_local_simulations.R"
))

packages <- c(
  "DESeq2", "edgeR", "limma",
  "BiocParallel", "statmod"
)

versions <- setNames(
  vapply(
    packages,
    function(p) as.character(packageVersion(p)),
    character(1)
  ),
  packages
)

cat("====================================================\n")
cat("BINF-6430 LOCAL SIMULATION BENCHMARK\n")
cat("Authors: Magali Eisik and Md Tariqul Islam\n")
cat("Mode:", mode, "\n")
cat("Datasets:", nrow(manifest), "\n")
cat("Workers:", workers, "\n")
cat("Methods:", length(methods), "\n")
cat("Planned method evaluations:",
    nrow(manifest) * length(methods), "\n")
cat("Nominal FDR:", alpha, "\n")
cat("====================================================\n")

# ============================================================
# 2. Standardized statistical results
# ============================================================

standardize <- function(
  gene, lfc, pvalue, padj
) {

  out <- data.frame(
    gene = as.character(gene),
    log2FC = as.numeric(lfc),
    pvalue = as.numeric(pvalue),
    padj = as.numeric(padj)
  )

  stopifnot(
    !anyDuplicated(out$gene),
    all(
      is.na(out$pvalue) |
        (out$pvalue >= 0 & out$pvalue <= 1)
    ),
    all(
      is.na(out$padj) |
        (out$padj >= 0 & out$padj <= 1)
    )
  )

  out
}

# ============================================================
# 3. Normalization helper
# ============================================================

normalize_tmm <- function(y) {

  if ("normLibSizes" %in%
      getNamespaceExports("edgeR")) {

    edgeR::normLibSizes(y, method = "TMM")

  } else {

    edgeR::calcNormFactors(y, method = "TMM")
  }
}

# ============================================================
# 4. Differential expression methods
# ============================================================

fit_method <- function(method, counts, pheno) {

  group <- factor(
    pheno$group,
    levels = c("Control", "Treatment")
  )

  pheno$group <- group

  design <- model.matrix(~ group, data = pheno)

  stopifnot(qr(design)$rank == ncol(design))

  if (method == "DESeq2") {

    dds <- DESeqDataSetFromMatrix(
      countData = counts,
      colData = pheno,
      design = ~ group
    )

    dds <- DESeq(
      dds,
      quiet = TRUE,
      parallel = FALSE
    )

    res <- results(
      dds,
      contrast = c(
        "group", "Treatment", "Control"
      ),
      alpha = alpha,
      independentFiltering = TRUE
    )

    return(standardize(
      rownames(res),
      res$log2FoldChange,
      res$pvalue,
      res$padj
    ))
  }

  y <- DGEList(
    counts = counts,
    group = group
  )

  y <- normalize_tmm(y)

  if (method == "edgeR_GLM_LRT") {

    y <- estimateDisp(y, design)

    fit <- glmFit(y, design)

    res <- glmLRT(fit, coef = 2)$table

    return(standardize(
      rownames(res),
      res$logFC,
      res$PValue,
      p.adjust(res$PValue, method = "BH")
    ))
  }

  if (method == "edgeR_QL") {

    y <- estimateDisp(y, design)

    fit <- glmQLFit(y, design)

    res <- glmQLFTest(fit, coef = 2)$table

    return(standardize(
      rownames(res),
      res$logFC,
      res$PValue,
      p.adjust(res$PValue, method = "BH")
    ))
  }

  if (method == "limma_voom") {

    v <- voom(y, design, plot = FALSE)

    fit <- eBayes(lmFit(v, design))

    res <- topTable(
      fit,
      coef = 2,
      number = Inf,
      sort.by = "none",
      adjust.method = "BH"
    )

    return(standardize(
      rownames(res),
      res$logFC,
      res$P.Value,
      res$adj.P.Val
    ))
  }

  stop("Unknown method: ", method)
}

# ============================================================
# 5. AUROC with average ranks for ties
# ============================================================

calculate_auc <- function(truth, score) {

  keep <- !is.na(truth) & is.finite(score)

  truth <- truth[keep]
  score <- score[keep]

  positives <- sum(truth)
  negatives <- sum(!truth)

  if (positives == 0L || negatives == 0L) {
    return(NA_real_)
  }

  ranks <- rank(score, ties.method = "average")

  (
    sum(ranks[truth]) -
      positives * (positives + 1) / 2
  ) / (positives * negatives)
}

safe_divide <- function(a, b) {
  if (b > 0) a / b else NA_real_
}

# ============================================================
# 6. Evaluate performance against injected truth
# ============================================================

evaluate <- function(res, truth, retained) {

  stopifnot(
    identical(
      sort(res$gene),
      sort(truth$gene[retained])
    )
  )

  idx <- match(truth$gene, res$gene)

  pvalue <- res$pvalue[idx]
  padj <- res$padj[idx]
  lfc <- res$log2FC[idx]

  is_de <- truth$is_de

  called <- retained &
    is.finite(padj) &
    padj <= alpha

  tested <- retained & is.finite(pvalue)

  eligible <- retained & is.finite(padj)

  TP <- sum(called & is_de)
  FP <- sum(called & !is_de)

  FN_retained <- sum(retained & is_de & !called)

  FN_overall <- sum(is_de & !called)

  TN_retained <- sum(retained & !is_de & !called)

  TN_overall <- sum(!is_de & !called)

  nde <- sum(is_de)
  nde_retained <- sum(is_de & retained)

  calls <- TP + FP

  directional_errors <- sum(
    called & is_de &
      is.finite(lfc) &
      sign(lfc) != sign(truth$true_log2FC)
  )

  # Rank-based AUROC uses available raw p-values.
  # Filtered or untested genes are excluded from this AUC.

  auc <- calculate_auc(
    is_de,
    ifelse(
      tested,
      -log10(pmax(pvalue, .Machine$double.xmin)),
      NA_real_
    )
  )

  data.frame(
    genes_generated = length(is_de),
    genes_retained = sum(retained),
    DE_injected = nde,
    DE_retained = nde_retained,
    DE_removed = nde - nde_retained,
    genes_tested = sum(tested),
    genes_eligible = sum(eligible),
    unavailable_pvalues = sum(retained & !tested),
    unavailable_padj = sum(retained & !eligible),
    calls = calls,
    TP = TP,
    FP = FP,
    FN_retained = FN_retained,
    FN_overall = FN_overall,
    TN_retained = TN_retained,
    TN_overall = TN_overall,
    FDP = if (calls == 0L) 0 else FP / calls,
    TPR_conditional = safe_divide(TP, nde_retained),
    TPR_overall = safe_divide(TP, nde),
    filtering_loss = safe_divide(
      nde - nde_retained, nde
    ),
    precision = safe_divide(TP, calls),
    FPR_conditional = safe_divide(
      FP, sum(retained & !is_de)
    ),
    AUROC = auc,
    directional_errors = directional_errors,
    zero_discoveries = calls == 0L
  )
}

# ============================================================
# 7. Benchmark one simulation dataset
# ============================================================

benchmark_dataset <- function(i) {

  spec <- manifest[i, , drop = FALSE]

  path <- file.path(
    output_dir,
    paste0(spec$dataset, "_benchmark.rds")
  )

  stopifnot(
    file.exists(spec$file),
    identical(
      unname(tools::md5sum(spec$file)),
      as.character(spec$md5)
    )
  )

  if (file.exists(path)) {

    previous <- readRDS(path)

    compatible <- identical(
      previous$script_md5, script_hash
    ) &&
      identical(
        previous$input_md5,
        as.character(spec$md5)
      ) &&
      identical(previous$versions, versions) &&
      identical(previous$R_version, R.version.string)

    if (!compatible) {
      stop(
        "Incompatible checkpoint: ", path,
        ". Archive before rerunning."
      )
    }

    if (
      nrow(previous$metrics) == length(methods) &&
      setequal(previous$metrics$method, methods) &&
      all(previous$metrics$status == "success")
    ) {

      return(previous$metrics)
    }

    # Failed methods are retried; successful methods
    # from a compatible checkpoint are preserved.

  } else {

    previous <- NULL
  }

  x <- readRDS(spec$file)

  stopifnot(
    identical(x$metadata$dataset, spec$dataset),
    identical(rownames(x$counts), x$truth$gene),
    identical(colnames(x$counts), rownames(x$pheno)),
    all(is.finite(x$counts)),
    all(x$counts >= 0),
    all(x$counts == floor(x$counts)),
    all(table(x$pheno$group) == spec$n)
  )

  retained <- rowSums(x$counts) >= 10

  counts <- x$counts[retained, , drop = FALSE]

  stopifnot(
    nrow(counts) > 0,
    all(colSums(counts) > 0)
  )

  records <- vector("list", length(methods))

  gene_results <- setNames(
    vector("list", length(methods)),
    methods
  )

  for (j in seq_along(methods)) {

    method <- methods[j]

    if (!is.null(previous)) {

      old <- previous$metrics[
        previous$metrics$method == method &
          previous$metrics$status == "success",
        ,
        drop = FALSE
      ]

      if (nrow(old) == 1L) {

        records[[j]] <- old
        gene_results[[method]] <-
          previous$gene_results[[method]]

        next
      }
    }

    started <- proc.time()[["elapsed"]]

    warnings_seen <- character()

    result <- tryCatch({

      res <- withCallingHandlers(

        fit_method(
          method,
          counts,
          x$pheno
        ),

        warning = function(w) {

          warnings_seen <<- c(
            warnings_seen,
            conditionMessage(w)
          )

          invokeRestart("muffleWarning")
        }
      )

      metrics <- evaluate(
        res,
        x$truth,
        retained
      )

      list(
        status = "success",
        error = "",
        metrics = metrics,
        genes = res
      )

    }, error = function(e) {

      list(
        status = "failed",
        error = conditionMessage(e),
        metrics = NULL,
        genes = NULL
      )
    })

    elapsed <- proc.time()[["elapsed"]] - started

    prefix <- data.frame(
      dataset = spec$dataset,
      simulator = spec$simulator,
      n = spec$n,
      prop_de = spec$prop_de,
      replicate = spec$replicate,
      method = method,
      cutoff = alpha,
      status = result$status,
      elapsed_seconds = elapsed,
      warnings = paste(
        unique(warnings_seen),
        collapse = " | "
      ),
      error = result$error
    )

    if (result$status == "success") {

      records[[j]] <- cbind(
        prefix,
        result$metrics
      )

      gene_results[[method]] <- result$genes

    } else {

      # Use an empty evaluation to establish schema,
      # then mark performance metrics unavailable.

      empty <- data.frame(
        gene = x$truth$gene[retained],
        log2FC = NA_real_,
        pvalue = NA_real_,
        padj = NA_real_
      )

      metrics <- evaluate(
        empty, x$truth, retained
      )

      metrics[1, ] <- NA

      records[[j]] <- cbind(prefix, metrics)
    }
  }

  metrics <- do.call(rbind, records)

  checkpoint <- list(
    dataset = spec$dataset,
    input_md5 = as.character(spec$md5),
    script_md5 = script_hash,
    versions = versions,
    R_version = R.version.string,
    alpha = alpha,
    metrics = metrics,
    gene_results = gene_results
  )

  tmp <- paste0(path, ".tmp")

  saveRDS(
    checkpoint,
    tmp,
    compress = "gzip"
  )

  stopifnot(file.rename(tmp, path))

  cat(
    spec$dataset,
    "| success:",
    sum(metrics$status == "success"),
    "| failed:",
    sum(metrics$status == "failed"),
    "\n"
  )

  metrics
}

# ============================================================
# 8. Parallel execution in bounded batches
# ============================================================

results_list <- vector("list", nrow(manifest))

indices <- seq_len(nrow(manifest))

batches <- split(
  indices,
  ceiling(indices / workers)
)

for (batch in batches) {

  current <- if (workers == 1L) {

    lapply(batch, benchmark_dataset)

  } else {

    parallel::mclapply(
      batch,
      benchmark_dataset,
      mc.cores = min(workers, length(batch)),
      mc.preschedule = FALSE,
      mc.set.seed = FALSE
    )
  }

  valid <- vapply(
    current,
    is.data.frame,
    logical(1)
  )

  if (!all(valid)) {

    print(current[!valid])

    stop(
      "Dataset-level execution failure. ",
      "Completed checkpoints are preserved."
    )
  }

  results_list[batch] <- current

  completed <- Filter(
    Negate(is.null),
    results_list
  )

  partial <- do.call(rbind, completed)

  write.csv(
    partial,
    file.path(table_dir, "replicate_metrics.csv"),
    row.names = FALSE
  )

  cat(
    "Progress:",
    length(completed), "/",
    nrow(manifest),
    "datasets\n"
  )
}

metrics <- do.call(rbind, results_list)

stopifnot(
  nrow(metrics) ==
    nrow(manifest) * length(methods),
  !anyDuplicated(
    metrics[, c("dataset", "method")]
  )
)

# ============================================================
# 9. Preliminary summary
# ============================================================

successful <- metrics$status == "success"

failed <- metrics[!successful, , drop = FALSE]

write.csv(
  failed,
  file.path(table_dir, "failed_method_evaluations.csv"),
  row.names = FALSE
)

summary_table <- data.frame(
  metric = c(
    "Datasets attempted",
    "Method evaluations attempted",
    "Successful evaluations",
    "Failed evaluations",
    "Zero-discovery evaluations",
    "Evaluations with warnings"
  ),
  value = c(
    nrow(manifest),
    nrow(metrics),
    sum(successful),
    sum(!successful),
    sum(metrics$zero_discoveries, na.rm = TRUE),
    sum(nzchar(metrics$warnings))
  )
)

write.csv(
  summary_table,
  file.path(table_dir, "benchmark_summary.csv"),
  row.names = FALSE
)

method_summary <- do.call(
  rbind,
  lapply(methods, function(m) {

    z <- metrics[metrics$method == m, ]

    ok <- z$status == "success"

    data.frame(
      method = m,
      attempted = nrow(z),
      successful = sum(ok),
      failed = sum(!ok),
      median_runtime_seconds = if (any(ok)) {
        median(z$elapsed_seconds[ok])
      } else {
        NA_real_
      },
      mean_FDP_descriptive = if (any(ok)) {
        mean(z$FDP[ok], na.rm = TRUE)
      } else {
        NA_real_
      },
      mean_TPR_conditional_descriptive = if (any(ok)) {
        mean(z$TPR_conditional[ok], na.rm = TRUE)
      } else {
        NA_real_
      },
      mean_TPR_overall_descriptive = if (any(ok)) {
        mean(z$TPR_overall[ok], na.rm = TRUE)
      } else {
        NA_real_
      }
    )
  })
)

write.csv(
  method_summary,
  file.path(table_dir, "method_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 10. Reproducibility provenance
# ============================================================

write.csv(
  data.frame(
    package = names(versions),
    version = unname(versions)
  ),
  file.path(table_dir, "package_versions.csv"),
  row.names = FALSE
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(table_dir, "sessionInfo.txt")
)

writeLines(
  c(
    paste("Execution date:", Sys.time()),
    paste("Mode:", mode),
    paste("Workers:", workers),
    paste("Datasets attempted:", nrow(manifest)),
    paste("Script MD5:", script_hash),
    paste("Nominal FDR:", alpha),
    "Primary design: ~ group",
    "Contrast: Treatment versus Control",
    "Common filter: total count >= 10",
    "DESeq2: default Cook filtering and independent filtering",
    "edgeR and limma: TMM normalization",
    "Multiple testing: Benjamini-Hochberg",
    "FDP = 0 when no discoveries",
    "Conditional power denominator: retained DE genes",
    "Overall power denominator: all injected DE genes",
    "AUROC: finite raw p-values only",
    "Failed method evaluations are not assigned FDP = 0",
    "S2 truth refers to injected effects",
    "Pilot summaries are descriptive, not final inference",
    "Original HPC results remain separate"
  ),
  file.path(table_dir, "benchmark_parameters.txt")
)

cat("\n===== BENCHMARK SUMMARY =====\n")
print(summary_table, row.names = FALSE)

cat("\n===== METHOD SUMMARY =====\n")
print(method_summary, row.names = FALSE)

cat("\nResults:", output_dir, "\n")
cat("Tables:", table_dir, "\n")

if (any(!successful)) {
  stop("Method failures detected. Inspect failure table.")
}

cat("\n===== SCRIPT 24 COMPLETED =====\n")
