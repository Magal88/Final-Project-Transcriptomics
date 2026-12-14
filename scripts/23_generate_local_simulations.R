#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 23_generate_local_simulations.R
# === BINF-6430 ACADEMIC HEADER END ===

options(stringsAsFactors = FALSE, warn = 1)

RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# ============================================================
# 1. Configuration
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

mode <- if (length(args)) args[1] else "pilot"

stopifnot(mode %in% c("pilot", "production"))

n_reps <- if (mode == "pilot") 5L else 50L

root <- "data/processed/reviewer_validation/simulation_v2"

cal_dir <- file.path(root, "calibration")

output_dir <- file.path(root, mode, "datasets")

table_dir <- file.path(
  "tables/reviewer_validation/simulation_generation",
  mode
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

s1_path <- file.path(cal_dir, "S1_NB_calibration.rds")
s2_path <- file.path(cal_dir, "S2_empirical_calibration.rds")

stopifnot(file.exists(s1_path), file.exists(s2_path))

s1 <- readRDS(s1_path)
s2 <- readRDS(s2_path)

cal_hash <- unname(tools::md5sum(c(s1_path, s2_path)))

generator_hash <- unname(tools::md5sum(
  "scripts/23_generate_local_simulations.R"
))

cat("====================================================\n")
cat("BINF-6430 LOCAL SIMULATION GENERATION\n")
cat("Authors: Magali Eisik and Md Tariqul Islam\n")
cat("Mode:", mode, "\n")
cat("Replicates per scenario:", n_reps, "\n")
cat("====================================================\n")

# ============================================================
# 2. Validate calibration objects
# ============================================================

params <- s1$parameters

stopifnot(
  nrow(params) >= 10000L,
  !anyDuplicated(params$gene),
  all(is.finite(params$mean_reference_count)),
  all(params$mean_reference_count > 0),
  all(is.finite(params$dispersion_intercept)),
  all(params$dispersion_intercept > 0),
  is.finite(s1$reference_library_size),
  s1$reference_library_size > 0,
  all(is.finite(s1$effective_library_sizes)),
  all(s1$effective_library_sizes > 0),
  ncol(s2$counts) == 11L,
  identical(colnames(s2$counts), rownames(s2$pheno)),
  all(is.finite(s2$counts)),
  all(s2$counts >= 0),
  all(s2$counts == floor(s2$counts))
)

# ============================================================
# 3. Simulation design grid
# ============================================================

grid_s1 <- expand.grid(
  simulator = "S1",
  n = c(3L, 6L, 12L),
  prop_de = c(0.05, 0.10, 0.25),
  replicate = seq_len(n_reps),
  KEEP.OUT.ATTRS = FALSE
)

grid_s2 <- expand.grid(
  simulator = "S2",
  n = c(3L, 5L),
  prop_de = c(0.05, 0.10, 0.25),
  replicate = seq_len(n_reps),
  KEEP.OUT.ATTRS = FALSE
)

grid <- rbind(grid_s1, grid_s2)

grid$dataset <- sprintf(
  "local_v2_%s_n%02d_DE%02d_rep%03d",
  grid$simulator,
  grid$n,
  round(100 * grid$prop_de),
  grid$replicate
)

# Seeds depend on scenario and replicate, not grid row order.
# Thus pilot replicates match the corresponding production
# replicates when calibration and software are unchanged.

grid$seed <- as.integer(
  64300000 +
  ifelse(grid$simulator == "S1", 1000000, 2000000) +
  grid$n * 10000 +
  round(grid$prop_de * 100) * 100 +
  grid$replicate
)

stopifnot(
  !anyDuplicated(grid$dataset),
  !anyDuplicated(grid$seed),
  nrow(grid) == 15L * n_reps
)

write.csv(
  grid,
  file.path(table_dir, "simulation_design_grid.csv"),
  row.names = FALSE
)

# ============================================================
# 4. S1: Parametric negative-binomial simulation
# ============================================================

generate_s1 <- function(n, prop_de) {

  ngenes <- 10000L

  selected <- sample.int(
    nrow(params),
    ngenes,
    replace = FALSE
  )

  p <- params[selected, , drop = FALSE]

  group <- factor(
    rep(c("Control", "Treatment"), each = n),
    levels = c("Control", "Treatment")
  )

  nde <- as.integer(round(ngenes * prop_de))

  de_idx <- sample.int(ngenes, nde)

  lfc <- numeric(ngenes)

  signs <- sample(
    rep(c(-1, 1), length.out = nde)
  )

  lfc[de_idx] <- signs

  # Sample empirical effective library sizes independently
  # of the assigned treatment group.

  lib_sizes <- sample(
    s1$effective_library_sizes,
    size = 2L * n,
    replace = TRUE
  )

  relative_lib <- lib_sizes /
    s1$reference_library_size

  mu <- outer(
    p$mean_reference_count,
    relative_lib
  )

  mu[, group == "Treatment"] <-
    mu[, group == "Treatment", drop = FALSE] *
    2^lfc

  counts <- matrix(
    rnbinom(
      n = ngenes * 2L * n,
      mu = as.vector(mu),
      size = rep(
        1 / p$dispersion_intercept,
        times = 2L * n
      )
    ),
    nrow = ngenes
  )

  sample_ids <- sprintf("Sample_%02d", seq_len(2L * n))

  rownames(counts) <- p$gene
  colnames(counts) <- sample_ids

  truth <- data.frame(
    gene = p$gene,
    is_de = lfc != 0,
    true_log2FC = lfc,
    reference_mean = p$mean_reference_count,
    dispersion = p$dispersion_intercept
  )

  pheno <- data.frame(
    group = group,
    source_sample = NA_character_,
    batch = NA_character_,
    simulated_effective_library_size = lib_sizes,
    row.names = sample_ids
  )

  list(
    counts = counts,
    pheno = pheno,
    truth = truth,
    genes_before_injection = ngenes,
    de_before_analysis_filter = nde
  )
}

# ============================================================
# 5. S2: Empirical resampling and binomial thinning
# ============================================================

generate_s2 <- function(n, prop_de) {

  stopifnot(2L * n <= ncol(s2$counts))

  selected <- sample.int(
    ncol(s2$counts),
    size = 2L * n,
    replace = FALSE
  )

  counts <- s2$counts[, selected, drop = FALSE]

  source_samples <- colnames(counts)

  original_pheno <- s2$pheno[selected, , drop = FALSE]

  group <- factor(
    sample(rep(c("Control", "Treatment"), each = n)),
    levels = c("Control", "Treatment")
  )

  # Match the historical replicate-specific
  # pre-injection expression filter.

  counts <- counts[
    rowSums(counts) >= 10,
    ,
    drop = FALSE
  ]

  ngenes <- nrow(counts)

  nde <- as.integer(round(ngenes * prop_de))

  stopifnot(ngenes > 0, nde > 0)

  de_idx <- sample.int(ngenes, nde)

  lfc <- numeric(ngenes)

  lfc[de_idx] <- rnorm(
    nde,
    mean = 0,
    sd = 0.8
  )

  # Binomial thinning reduces counts in one group.
  # Positive injected effects thin controls.
  # Negative injected effects thin treatments.

  for (j in seq_len(ncol(counts))) {

    prob <- rep(1, ngenes)

    if (group[j] == "Control") {

      positive <- lfc > 0

      prob[positive] <- 2^(-lfc[positive])

    } else {

      negative <- lfc < 0

      prob[negative] <- 2^(lfc[negative])
    }

    counts[, j] <- rbinom(
      ngenes,
      size = counts[, j],
      prob = prob
    )
  }

  sample_ids <- sprintf(
    "Sample_%02d",
    seq_len(2L * n)
  )

  colnames(counts) <- sample_ids

  truth <- data.frame(
    gene = rownames(counts),
    is_de = lfc != 0,
    true_log2FC = lfc
  )

  pheno <- data.frame(
    group = group,
    source_sample = source_samples,
    batch = as.character(original_pheno$batch),
    simulated_effective_library_size = NA_real_,
    row.names = sample_ids
  )

  list(
    counts = counts,
    pheno = pheno,
    truth = truth,
    genes_before_injection = ngenes,
    de_before_analysis_filter = sum(truth$is_de)
  )
}

# ============================================================
# 6. Validate each generated dataset
# ============================================================

validate_dataset <- function(x, spec) {

  stopifnot(
    is.matrix(x$counts),
    nrow(x$counts) > 0,
    ncol(x$counts) == 2L * spec$n,
    !anyDuplicated(rownames(x$counts)),
    !anyDuplicated(colnames(x$counts)),
    all(is.finite(x$counts)),
    all(x$counts >= 0),
    all(x$counts == floor(x$counts)),
    all(colSums(x$counts) > 0),
    identical(
      colnames(x$counts),
      rownames(x$pheno)
    ),
    identical(
      rownames(x$counts),
      as.character(x$truth$gene)
    ),
    !anyNA(x$truth$is_de),
    all(is.finite(x$truth$true_log2FC)),
    all(
      x$truth$is_de ==
        (x$truth$true_log2FC != 0)
    ),
    all(table(x$pheno$group) == spec$n),
    nrow(x$truth) == x$genes_before_injection,
    sum(x$truth$is_de) == x$de_before_analysis_filter,
    identical(x$metadata$dataset, spec$dataset),
    identical(x$metadata$seed, spec$seed),
    identical(x$metadata$calibration_md5, cal_hash),
    identical(x$metadata$generator_md5, generator_hash)
  )

  if (spec$simulator == "S1") {

    stopifnot(
      nrow(x$counts) == 10000L,
      sum(x$truth$is_de) ==
        round(10000 * spec$prop_de)
    )

  } else {

    stopifnot(
      !anyNA(x$pheno$source_sample),
      !anyDuplicated(x$pheno$source_sample),
      all(
        x$pheno$source_sample %in%
          colnames(s2$counts)
      )
    )
  }

  invisible(TRUE)
}

# ============================================================
# 7. Dataset generation and checkpointing
# ============================================================

generate_one <- function(spec) {

  path <- file.path(
    output_dir,
    paste0(spec$dataset, ".rds")
  )

  started <- proc.time()[["elapsed"]]

  status <- "generated"

  if (file.exists(path)) {

    existing <- tryCatch({

      obj <- readRDS(path)

      validate_dataset(obj, spec)

      obj

    }, error = function(e) NULL)

    if (!is.null(existing)) {

      x <- existing
      status <- "checkpoint_reused"

    } else {

      stop(
        "Invalid or incompatible checkpoint: ",
        path,
        ". Archive it before regeneration."
      )
    }

  } else {

    set.seed(spec$seed)

    x <- if (spec$simulator == "S1") {

      generate_s1(spec$n, spec$prop_de)

    } else {

      generate_s2(spec$n, spec$prop_de)
    }

    x$metadata <- list(
      dataset = spec$dataset,
      simulator = spec$simulator,
      n = spec$n,
      prop_de = spec$prop_de,
      replicate = spec$replicate,
      seed = spec$seed,
      calibration_md5 = cal_hash,
      generator_md5 = generator_hash,
      provenance = "Independent local simulation v2"
    )

    validate_dataset(x, spec)

    # Write to a temporary file before atomic rename.

    tmp <- paste0(path, ".tmp")

    saveRDS(x, tmp, compress = "gzip")

    stopifnot(file.rename(tmp, path))
  }

  # Preserve all pre-analysis genes in the saved object.
  # Record the effect of the common analysis filter separately.

  keep <- rowSums(x$counts) >= 10

  batch_rank <- NA_integer_
  batch_columns <- NA_integer_

  if (spec$simulator == "S2") {

    batch <- factor(x$pheno$batch)

    design <- if (nlevels(batch) > 1L) {

      model.matrix(
        ~ batch + group,
        data = transform(x$pheno, batch = batch)
      )

    } else {

      model.matrix(~ group, data = x$pheno)
    }

    batch_rank <- qr(design)$rank
    batch_columns <- ncol(design)
  }

  data.frame(
    dataset = spec$dataset,
    simulator = spec$simulator,
    n = spec$n,
    prop_de = spec$prop_de,
    replicate = spec$replicate,
    seed = spec$seed,
    status = status,
    genes_generated = nrow(x$counts),
    DE_injected = sum(x$truth$is_de),
    genes_after_analysis_filter = sum(keep),
    DE_after_analysis_filter = sum(x$truth$is_de & keep),
    DE_removed_by_filter = sum(x$truth$is_de & !keep),
    realized_DE_fraction = mean(x$truth$is_de),
    zero_fraction = mean(x$counts == 0),
    median_library_size = median(colSums(x$counts)),
    batch_design_rank = batch_rank,
    batch_design_columns = batch_columns,
    file_bytes = file.info(path)$size,
    md5 = unname(tools::md5sum(path)),
    elapsed_seconds = proc.time()[["elapsed"]] - started,
    file = path,
    error = ""
  )
}

# ============================================================
# 8. Execute simulation grid with failure accounting
# ============================================================

records <- vector("list", nrow(grid))

for (i in seq_len(nrow(grid))) {

  spec <- grid[i, , drop = FALSE]

  cat(
    sprintf(
      "[%03d/%03d] %s ",
      i, nrow(grid), spec$dataset
    )
  )

  records[[i]] <- tryCatch({

    result <- generate_one(spec)

    cat(result$status, "\n")

    result

  }, error = function(e) {

    cat("FAILED:", conditionMessage(e), "\n")

    data.frame(
      dataset = spec$dataset,
      simulator = spec$simulator,
      n = spec$n,
      prop_de = spec$prop_de,
      replicate = spec$replicate,
      seed = spec$seed,
      status = "failed",
      genes_generated = NA_integer_,
      DE_injected = NA_integer_,
      genes_after_analysis_filter = NA_integer_,
      DE_after_analysis_filter = NA_integer_,
      DE_removed_by_filter = NA_integer_,
      realized_DE_fraction = NA_real_,
      zero_fraction = NA_real_,
      median_library_size = NA_real_,
      batch_design_rank = NA_integer_,
      batch_design_columns = NA_integer_,
      file_bytes = NA_real_,
      md5 = NA_character_,
      elapsed_seconds = NA_real_,
      file = NA_character_,
      error = conditionMessage(e)
    )
  })

  # Persist manifest after every completed attempt.

  write.csv(
    do.call(rbind, records[seq_len(i)]),
    file.path(table_dir, "simulation_manifest.csv"),
    row.names = FALSE
  )
}

manifest <- do.call(rbind, records)

successful <- manifest$status != "failed"

# ============================================================
# 9. Scenario-level summary
# ============================================================

scenario_grid <- unique(
  grid[, c("simulator", "n", "prop_de")]
)

scenario_summary <- do.call(
  rbind,
  lapply(seq_len(nrow(scenario_grid)), function(i) {

    g <- scenario_grid[i, , drop = FALSE]

    z <- manifest[
      manifest$simulator == g$simulator &
      manifest$n == g$n &
      manifest$prop_de == g$prop_de,
      ,
      drop = FALSE
    ]

    ok <- z$status != "failed"

    data.frame(
      g,
      attempted = nrow(z),
      successful = sum(ok),
      failed = sum(!ok),
      median_genes = if (any(ok))
        median(z$genes_generated[ok]) else NA_real_,
      median_injected_DE = if (any(ok))
        median(z$DE_injected[ok]) else NA_real_,
      mean_DE_removed = if (any(ok))
        mean(z$DE_removed_by_filter[ok]) else NA_real_
    )
  })
)

write.csv(
  scenario_summary,
  file.path(table_dir, "scenario_generation_summary.csv"),
  row.names = FALSE
)

write.csv(
  manifest[!successful, , drop = FALSE],
  file.path(table_dir, "failed_simulations.csv"),
  row.names = FALSE
)

summary_table <- data.frame(
  metric = c(
    "Planned datasets",
    "Successful datasets",
    "Failed datasets",
    "S1 successful",
    "S2 successful",
    "Checkpoint datasets reused",
    "Total file size MiB"
  ),
  value = c(
    nrow(grid),
    sum(successful),
    sum(!successful),
    sum(successful & manifest$simulator == "S1"),
    sum(successful & manifest$simulator == "S2"),
    sum(manifest$status == "checkpoint_reused"),
    sum(manifest$file_bytes, na.rm = TRUE) / 1024^2
  )
)

write.csv(
  summary_table,
  file.path(table_dir, "generation_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 10. Provenance
# ============================================================

writeLines(
  c(
    paste("Execution date:", Sys.time()),
    paste("Mode:", mode),
    paste("Replicates per scenario:", n_reps),
    paste("S1 calibration MD5:", cal_hash[1]),
    paste("S2 calibration MD5:", cal_hash[2]),
    paste("Generator MD5:", generator_hash),
    "S1 genes per dataset: 10000",
    "S1 dispersion: intercept-only robust edgeR",
    "S1 effect size: balanced log2FC +/-1",
    "S1 effective library sizes: empirical sampling",
    "S2 sample selection: without replacement",
    "S2 effect sizes: Normal(0, 0.8^2)",
    "S2 treatment assignment: randomized",
    "S2 differential expression: binomial thinning",
    "Common analysis filter: total count >= 10",
    "Pre-analysis truth retained in dataset objects",
    "S2 injected effects are not complete biological truth",
    "Original HPC outputs remain separate"
  ),
  file.path(table_dir, "generation_parameters.txt")
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(table_dir, "sessionInfo.txt")
)

cat("\n===== GENERATION SUMMARY =====\n")
print(summary_table, row.names = FALSE)

cat("\n===== SCENARIO SUMMARY =====\n")
print(scenario_summary, row.names = FALSE)

cat("\nDataset directory:", output_dir, "\n")
cat("Manifest directory:", table_dir, "\n")

if (any(!successful)) {

  stop(
    sum(!successful),
    " simulations failed. Inspect failed_simulations.csv."
  )
}

cat("\n===== SCRIPT 23 COMPLETED =====\n")
