#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 21_simulation_inventory_and_validation.R
# === BINF-6430 ACADEMIC HEADER END ===

options(stringsAsFactors = FALSE, warn = 1)

set.seed(6430)

# ==============================================================================
# 1. Configuration
# ==============================================================================

result_dir <- "data/processed/results_sim"

output_dir <- file.path(
  "tables",
  "reviewer_validation",
  "simulation_inventory"
)

figure_dir <- file.path(
  "figures",
  "reviewer_validation",
  "simulation_inventory"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists("data/processed/bottomly_filtered.rds")
)

cat("============================================================\n")
cat("BINF-6430 HISTORICAL SIMULATION INVENTORY\n")
cat("Authors: Magali Eisik and Md Tariqul Islam\n")
cat("============================================================\n")

# ==============================================================================
# 2. Historical simulation design
# ==============================================================================

S1 <- expand.grid(
  simulator = "S1",
  n = c(3L, 6L, 12L),
  prop_de = c(0.05, 0.10, 0.25),
  replicate = seq_len(50L),
  KEEP.OUT.ATTRS = FALSE
)

S2 <- expand.grid(
  simulator = "S2",
  n = c(3L, 5L),
  prop_de = c(0.05, 0.10, 0.25),
  replicate = seq_len(50L),
  KEEP.OUT.ATTRS = FALSE
)

planned <- rbind(S1, S2)

stopifnot(
  nrow(S1) == 450L,
  nrow(S2) == 300L,
  nrow(planned) == 750L
)

write.csv(
  planned,
  file.path(output_dir, "planned_simulation_grid.csv"),
  row.names = FALSE
)

cat("\nPlanned S1 datasets:", nrow(S1), "\n")
cat("Planned S2 datasets:", nrow(S2), "\n")
cat("Planned total datasets:", nrow(planned), "\n")

# ==============================================================================
# 3. Historical result file discovery
# ==============================================================================

files <- if (dir.exists(result_dir)) {
  sort(list.files(
    result_dir,
    pattern = "\\.rds$",
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
  ))
} else {
  character()
}

cat("Available historical RDS files:", length(files), "\n")

required_fields <- c(
  "dataset",
  "simulator",
  "n",
  "prop_de",
  "method",
  "cutoff",
  "calls",
  "FDR",
  "TPR",
  "failed"
)

# ==============================================================================
# 4. Validate historical RDS structure
# ==============================================================================

empty_audit <- data.frame(
  file = character(),
  bytes = numeric(),
  readable = logical(),
  valid_schema = logical(),
  records = integer(),
  dataset = character(),
  simulator = character(),
  n = integer(),
  prop_de = numeric(),
  error = character()
)

audit_file <- function(path) {

  record <- data.frame(
    file = path,
    bytes = file.info(path)$size,
    readable = FALSE,
    valid_schema = FALSE,
    records = NA_integer_,
    dataset = NA_character_,
    simulator = NA_character_,
    n = NA_integer_,
    prop_de = NA_real_,
    error = ""
  )

  tryCatch({

    x <- readRDS(path)

    record$readable <- TRUE

    if (!is.data.frame(x)) {
      stop("RDS object is not a data.frame")
    }

    record$records <- nrow(x)

    if (nrow(x) == 0L) {
      stop("Empty result table")
    }

    missing_fields <- setdiff(required_fields, names(x))

    if (length(missing_fields)) {
      stop(
        "Missing fields: ",
        paste(missing_fields, collapse = ", ")
      )
    }

    for (field in c("dataset", "simulator", "n", "prop_de")) {

      values <- unique(x[[field]])

      if (length(values) != 1L || anyNA(values)) {
        stop("Inconsistent metadata: ", field)
      }
    }

    record$dataset <- as.character(x$dataset[1])

    record$simulator <- toupper(
      as.character(x$simulator[1])
    )

    sample_n <- as.numeric(as.character(x$n[1]))

    record$prop_de <- as.numeric(
      as.character(x$prop_de[1])
    )

    if (
      !is.finite(sample_n) ||
      sample_n <= 0 ||
      sample_n != floor(sample_n)
    ) {
      stop("Invalid sample size")
    }

    record$n <- as.integer(sample_n)

    if (
      !is.finite(record$prop_de) ||
      record$prop_de < 0 ||
      record$prop_de > 1
    ) {
      stop("Invalid DE proportion")
    }

    if (!nzchar(trimws(record$dataset))) {
      stop("Empty dataset identifier")
    }

    record$valid_schema <- TRUE

    record

  }, error = function(e) {

    record$error <- conditionMessage(e)

    record
  })
}

audit <- if (length(files)) {
  do.call(rbind, lapply(files, audit_file))
} else {
  empty_audit
}

write.csv(
  audit,
  file.path(output_dir, "simulation_file_audit.csv"),
  row.names = FALSE
)

# ==============================================================================
# 5. Duplicate dataset audit
# ==============================================================================

valid <- audit[audit$valid_schema, , drop = FALSE]

duplicate_flag <- duplicated(valid$dataset) |
  duplicated(valid$dataset, fromLast = TRUE)

duplicates <- valid[duplicate_flag, , drop = FALSE]

write.csv(
  duplicates,
  file.path(output_dir, "duplicate_datasets.csv"),
  row.names = FALSE
)

unique_valid <- valid[!duplicate_flag, , drop = FALSE]

# ==============================================================================
# 6. Planned versus observed scenario coverage
# ==============================================================================

scenario_fields <- c("simulator", "n", "prop_de")

coverage <- unique(planned[, scenario_fields])

coverage$expected <- 50L

coverage$observed <- vapply(
  seq_len(nrow(coverage)),
  function(i) {

    as.integer(sum(
      unique_valid$simulator == coverage$simulator[i] &
      unique_valid$n == coverage$n[i] &
      abs(
        unique_valid$prop_de - coverage$prop_de[i]
      ) < 1e-8
    ))
  },
  integer(1)
)

coverage$missing <- pmax(
  coverage$expected - coverage$observed,
  0L
)

coverage$excess <- pmax(
  coverage$observed - coverage$expected,
  0L
)

coverage$coverage_percent <- (
  100 * coverage$observed / coverage$expected
)

coverage$status <- ifelse(
  coverage$observed == coverage$expected,
  "Expected count",
  ifelse(
    coverage$observed == 0L,
    "Missing",
    ifelse(
      coverage$observed > coverage$expected,
      "Excess",
      "Incomplete"
    )
  )
)

coverage$scenario <- paste0(
  coverage$simulator,
  "_n", coverage$n,
  "_DE", round(100 * coverage$prop_de)
)

write.csv(
  coverage,
  file.path(output_dir, "scenario_coverage.csv"),
  row.names = FALSE
)

# ==============================================================================
# 7. Unexpected scenarios
# ==============================================================================

expected_key <- with(
  coverage,
  paste(
    simulator,
    n,
    sprintf("%.8f", prop_de),
    sep = "|"
  )
)

observed_key <- with(
  unique_valid,
  paste(
    simulator,
    n,
    sprintf("%.8f", prop_de),
    sep = "|"
  )
)

unexpected <- unique_valid[
  !observed_key %in% expected_key,
  ,
  drop = FALSE
]

write.csv(
  unexpected,
  file.path(output_dir, "unexpected_scenarios.csv"),
  row.names = FALSE
)

# ==============================================================================
# 8. Historical summary table inventory
# ==============================================================================

historical_tables <- c(
  "tables/fdr_barplot_S1.csv",
  "tables/paper_methods_FDR_TPR.csv",
  "tables/sim_A4_raw_vs_TMM.csv",
  "tables/sim_summary_FDR05.csv"
)

table_inventory <- data.frame(
  file = historical_tables,
  available = file.exists(historical_tables),
  bytes = file.info(historical_tables)$size,
  readable = FALSE,
  rows = NA_integer_,
  columns = NA_integer_,
  md5 = NA_character_,
  error = ""
)

for (i in seq_len(nrow(table_inventory))) {

  if (!table_inventory$available[i]) {
    table_inventory$error[i] <- "File unavailable"
    next
  }

  path <- table_inventory$file[i]

  tryCatch({

    x <- read.csv(path, check.names = FALSE)

    table_inventory$readable[i] <- TRUE
    table_inventory$rows[i] <- nrow(x)
    table_inventory$columns[i] <- ncol(x)

    table_inventory$md5[i] <- unname(
      tools::md5sum(path)
    )

  }, error = function(e) {

    table_inventory$error[i] <<- conditionMessage(e)

  })
}

write.csv(
  table_inventory,
  file.path(output_dir, "historical_summary_inventory.csv"),
  row.names = FALSE
)

# ==============================================================================
# 9. Validate Bottomly input for subsequent simulations
# ==============================================================================

bottomly <- readRDS(
  "data/processed/bottomly_filtered.rds"
)

stopifnot(
  all(c("counts", "pheno") %in% names(bottomly))
)

counts <- as.matrix(bottomly$counts)

pheno <- as.data.frame(bottomly$pheno)

stopifnot(
  identical(colnames(counts), rownames(pheno)),
  !anyNA(counts),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == floor(counts)),
  all(rowSums(counts) >= 10),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts)),
  all(c("strain", "experiment.number") %in% names(pheno)),
  !anyNA(pheno$strain),
  !anyNA(pheno$experiment.number)
)

stopifnot(
  nrow(counts) == 11870L,
  ncol(counts) == 21L
)


# Standardize original Bottomly strain labels.
# Preserve the original phenotype data.

strain_original <- trimws(as.character(pheno$strain))

strain_map <- c(
  "B6" = "B6",
  "C57BL/6J" = "B6",
  "C57BL6J" = "B6",
  "C57BL.6J" = "B6",
  "D2" = "D2",
  "DBA/2J" = "D2",
  "DBA2J" = "D2",
  "DBA.2J" = "D2"
)

strain_standardized <- unname(
  strain_map[strain_original]
)

if (anyNA(strain_standardized)) {
  stop(
    "Unrecognized strain labels: ",
    paste(
      unique(strain_original[is.na(strain_standardized)]),
      collapse = ", "
    )
  )
}

strain_standardized <- factor(
  strain_standardized,
  levels = c("B6", "D2")
)

strain_counts <- table(strain_standardized)

stopifnot(
  sum(strain_counts) == ncol(counts),
  unname(strain_counts["B6"]) == 10L,
  unname(strain_counts["D2"]) == 11L
)

strain_mapping <- data.frame(
  sample = rownames(pheno),
  original_strain = strain_original,
  standardized_strain = strain_standardized,
  batch = pheno$experiment.number
)

write.csv(
  strain_mapping,
  file.path(output_dir, "bottomly_strain_mapping.csv"),
  row.names = FALSE
)

strain_batch <- as.data.frame.matrix(
  table(
    strain_standardized,
    pheno$experiment.number
  )
)

write.csv(
  strain_batch,
  file.path(output_dir, "bottomly_strain_by_batch.csv")
)

cat("\n===== VALIDATED STRAIN DISTRIBUTION =====\n")
print(strain_counts)

cat("\n===== VALIDATED STRAIN BY BATCH =====\n")
print(strain_batch)

input_summary <- data.frame(
  metric = c(
    "Genes",
    "Biological samples",
    "B6 samples",
    "D2 samples",
    "Sequencing batches",
    "Minimum gene total count",
    "Missing count values"
  ),
  value = c(
    nrow(counts),
    ncol(counts),
    sum(strain_standardized == "B6"),
    sum(strain_standardized == "D2"),
    length(unique(pheno$experiment.number)),
    min(rowSums(counts)),
    sum(is.na(counts))
  )
)

write.csv(
  input_summary,
  file.path(output_dir, "bottomly_input_validation.csv"),
  row.names = FALSE
)

# ==============================================================================
# 10. Overall simulation inventory summary
# ==============================================================================

inventory_summary <- data.frame(
  metric = c(
    "Expected S1 replicates",
    "Expected S2 replicates",
    "Expected total replicates",
    "Available RDS files",
    "Readable RDS files",
    "Schema-valid RDS files",
    "Files with duplicate dataset IDs",
    "Unexpected scenario files",
    "Unique valid datasets in expected scenarios",
    "Expected scenarios",
    "Scenarios with expected counts",
    "Missing scenario slots",
    "Excess scenario datasets",
    "Historical summary tables available",
    "Historical summary tables readable",
    "Bottomly genes",
    "Bottomly biological samples"
  ),
  value = c(
    nrow(S1),
    nrow(S2),
    nrow(planned),
    length(files),
    sum(audit$readable),
    sum(audit$valid_schema),
    nrow(duplicates),
    nrow(unexpected),
    sum(coverage$observed),
    nrow(coverage),
    sum(coverage$observed == coverage$expected),
    sum(coverage$missing),
    sum(coverage$excess),
    sum(table_inventory$available),
    sum(table_inventory$readable),
    nrow(counts),
    ncol(counts)
  )
)

write.csv(
  inventory_summary,
  file.path(output_dir, "simulation_inventory_summary.csv"),
  row.names = FALSE
)

# ==============================================================================
# 11. Simulation coverage figure
# ==============================================================================

draw_coverage <- function() {

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par), add = TRUE)

  par(mar = c(9, 5, 4, 2) + 0.1)

  values <- rbind(
    coverage$expected,
    coverage$observed
  )

  barplot(
    values,
    beside = TRUE,
    names.arg = coverage$scenario,
    las = 2,
    cex.names = 0.75,
    col = c("#4477AA", "#228833"),
    border = NA,
    ylim = c(0, max(60, max(values) * 1.15)),
    ylab = "Number of simulation datasets",
    main = "Historical simulation inventory"
  )

  legend(
    "topright",
    legend = c("Planned", "Available locally"),
    fill = c("#4477AA", "#228833"),
    bty = "n",
    cex = 0.85
  )
}

png(
  file.path(figure_dir, "Figure_01_simulation_coverage.png"),
  width = 3000,
  height = 1800,
  res = 300
)

draw_coverage()

dev.off()

pdf(
  file.path(figure_dir, "Figure_01_simulation_coverage.pdf"),
  width = 10,
  height = 6
)

draw_coverage()

dev.off()

# ==============================================================================
# 12. Computational provenance
# ==============================================================================

provenance_files <- c(
  "data/processed/bottomly_filtered.rds",
  historical_tables[file.exists(historical_tables)],
  files
)

checksums <- tools::md5sum(provenance_files)

write.csv(
  data.frame(
    file = names(checksums),
    md5 = unname(checksums)
  ),
  file.path(output_dir, "input_checksums.csv"),
  row.names = FALSE
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(output_dir, "sessionInfo.txt")
)

writeLines(
  c(
    paste("Execution date:", Sys.time()),
    paste("R version:", R.version.string),
    paste("Platform:", R.version$platform),
    paste("Historical result directory:", result_dir),
    paste("Random seed:", 6430),
    paste("OMP_NUM_THREADS:", Sys.getenv("OMP_NUM_THREADS")),
    paste("OPENBLAS_NUM_THREADS:", Sys.getenv("OPENBLAS_NUM_THREADS")),
    paste("MKL_NUM_THREADS:", Sys.getenv("MKL_NUM_THREADS")),
    "Historical HPC results are distinct from new local simulations.",
    "Scenario coverage does not establish exact replicate identity.",
    "Summary tables cannot replace replicate-level uncertainty analysis."
  ),
  file.path(output_dir, "inventory_parameters.txt")
)

# ==============================================================================
# 13. Final reporting
# ==============================================================================

cat("\n===== SIMULATION INVENTORY SUMMARY =====\n")

print(inventory_summary, row.names = FALSE)

cat("\n===== SCENARIO COVERAGE =====\n")

print(coverage, row.names = FALSE)

cat("\n===== HISTORICAL SUMMARY TABLES =====\n")

print(table_inventory, row.names = FALSE)

cat("\n===== BOTTOMLY INPUT VALIDATION =====\n")

print(input_summary, row.names = FALSE)

if (!length(files)) {

  cat("\nSTATUS: Historical replicate files unavailable locally.\n")
  cat("Historical summary tables remain separately documented.\n")
  cat("Proceed with a separately identified local simulation extension.\n")

} else if (
  any(!audit$valid_schema) ||
  nrow(duplicates) > 0L ||
  nrow(unexpected) > 0L ||
  any(coverage$observed != coverage$expected)
) {

  cat("\nSTATUS: Historical inventory requires investigation.\n")

} else {

  cat("\nSTATUS: Expected historical scenario counts available.\n")
  cat("Exact replicate identities require additional verification.\n")

}

cat("\nTables:", output_dir, "\n")
cat("Figures:", figure_dir, "\n")
cat("\n===== SCRIPT 21 COMPLETED =====\n")
