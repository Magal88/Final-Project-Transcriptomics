#!/usr/bin/env Rscript

# ============================================================
# BINF-6430 Final Group Research Project
# Northeastern University
# Authors: Magali Eisik and Md Tariqul Islam
#
# Script 28A: Audit Failure Diagnostics
# ============================================================

root <- "tables/reviewer_validation/final_audit"

cat("\n===== SCRIPT 28A: FAILURE DIAGNOSTICS =====\n")

metrics <- read.csv(
  file.path(root, "metric_recalculation_audit.csv")
)

mc <- read.csv(
  file.path(root, "monte_carlo_recalculation_audit.csv")
)

failures <- read.csv(
  file.path(root, "failed_checks.csv")
)

provenance <- read.csv(
  file.path(root, "provenance_audit.csv")
)

cat("\n===== 1. FAILED AUDIT SECTIONS =====\n")

print(table(failures$section))

print(failures, row.names = FALSE)

cat("\n===== 2. FAILED GENE-LEVEL METRICS =====\n")

bad <- metrics[!metrics$passed, ]

bad$absolute_difference <- abs(
  bad$recalculated - bad$published
)

bad$checkpoint_difference <- abs(
  bad$checkpoint - bad$published
)

print(bad, row.names = FALSE, digits = 16)

cat("\nFailures by metric:\n")
print(table(bad$metric))

cat("\nFailures by model and method:\n")
print(table(bad$model, bad$method))

cat("\n===== 3. FAILED MONTE CARLO ESTIMATES =====\n")

bad_mc <- mc[!mc$passed, ]

bad_mc$mean_difference <- abs(
  bad_mc$recalculated_mean -
    bad_mc$published_mean
)

bad_mc$mcse_difference <- abs(
  bad_mc$recalculated_mcse -
    bad_mc$published_mcse
)

print(
  bad_mc,
  row.names = FALSE,
  digits = 16
)

cat("\nFailures by analysis:\n")
print(table(bad_mc$analysis))

cat("\n===== 4. CONFIDENCE INTERVAL DIAGNOSTICS =====\n")

cat(
  "Exact normal multiplier:",
  format(qnorm(0.975), digits = 16),
  "\n"
)

cat(
  "Rounded multiplier:",
  1.96,
  "\n"
)

cat(
  "Multiplier difference:",
  abs(1.96 - qnorm(0.975)),
  "\n"
)

cat("\n===== 5. PROVENANCE CHECK =====\n")

print(table(provenance$script_match))

cat("\n===== 6. DIAGNOSTIC SUMMARY =====\n")

cat(
  "Failed metric checks:",
  nrow(bad), "\n"
)

cat(
  "Failed AUROC checks:",
  sum(bad$metric == "AUROC"), "\n"
)

cat(
  "Failed non-AUROC checks:",
  sum(bad$metric != "AUROC"), "\n"
)

cat(
  "Failed pooled MC estimates:",
  nrow(bad_mc), "\n"
)

cat(
  "Script checksum mismatches:",
  sum(!provenance$script_match), "\n"
)

cat("\n===== SCRIPT 28A COMPLETED =====\n")

