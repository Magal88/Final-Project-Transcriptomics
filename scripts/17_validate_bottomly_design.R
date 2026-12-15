#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 17_validate_bottomly_design.R
# === BINF-6430 ACADEMIC HEADER END ===

# BINF 6430 Final Project
# Bottomly dataset and design identifiability validation
# Authors: Magali Eisik and Md Tariqul Islam

options(stringsAsFactors = FALSE)

outdir <- "tables/reviewer_validation"
figdir <- "figures/reviewer_validation"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

# 1. Load processed data
d <- readRDS("data/processed/bottomly_filtered.rds")

counts <- d$counts
metadata <- d$pheno

# 2. Validate input data
stopifnot(
  ncol(counts) == nrow(metadata),
  identical(colnames(counts), rownames(metadata)),
  !anyNA(counts),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == round(counts)),
  !anyDuplicated(rownames(counts)),
  !anyNA(metadata$strain),
  !anyNA(metadata$experiment.number)
)

# 3. Explicit reference levels
metadata$strain <- factor(
  metadata$strain,
  levels = c("C57BL/6J", "DBA/2J")
)

metadata$batch <- factor(
  metadata$experiment.number,
  levels = c(4, 6, 7)
)

stopifnot(
  !anyNA(metadata$strain),
  !anyNA(metadata$batch)
)

# 4. Dataset summary
dataset_summary <- data.frame(
  metric = c(
    "Biological samples",
    "Retained genes",
    "C57BL/6J samples",
    "DBA/2J samples",
    "Sequencing batches",
    "Minimum total gene count",
    "Missing count values"
  ),
  value = c(
    ncol(counts),
    nrow(counts),
    sum(metadata$strain == "C57BL/6J"),
    sum(metadata$strain == "DBA/2J"),
    nlevels(metadata$batch),
    min(rowSums(counts)),
    sum(is.na(counts))
  )
)

write.csv(
  dataset_summary,
  file.path(outdir, "bottomly_dataset_summary.csv"),
  row.names = FALSE
)

# 5. Strain-by-batch contingency table
batch_table <- table(
  Strain = metadata$strain,
  Batch = metadata$batch
)

write.csv(
  as.data.frame.matrix(batch_table),
  file.path(outdir, "strain_by_batch.csv")
)

# 6. Compare experimental designs
design_unadjusted <- model.matrix(
  ~ strain,
  data = metadata
)

design_adjusted <- model.matrix(
  ~ batch + strain,
  data = metadata
)

design_interaction <- model.matrix(
  ~ batch * strain,
  data = metadata
)

# Deliberately confounded hypothetical design
metadata$confounded_batch <- factor(
  as.character(metadata$strain)
)

design_confounded <- model.matrix(
  ~ confounded_batch + strain,
  data = metadata
)

# 7. Model rank diagnostics
audit_design <- function(design, model_name) {

  design_rank <- qr(design)$rank

  data.frame(
    model = model_name,
    samples = nrow(design),
    coefficients = ncol(design),
    rank = design_rank,
    full_rank = design_rank == ncol(design),
    residual_df = nrow(design) - design_rank
  )
}

design_audit <- rbind(
  audit_design(
    design_unadjusted,
    "Unadjusted: ~ strain"
  ),
  audit_design(
    design_adjusted,
    "Adjusted: ~ batch + strain"
  ),
  audit_design(
    design_interaction,
    "Interaction: ~ batch * strain"
  ),
  audit_design(
    design_confounded,
    "Hypothetical perfect confounding"
  )
)

write.csv(
  design_audit,
  file.path(outdir, "bottomly_design_rank_audit.csv"),
  row.names = FALSE
)

write.csv(
  design_adjusted,
  file.path(outdir, "bottomly_adjusted_design_matrix.csv")
)

# 8. Sample-level library size summary
sample_summary <- data.frame(
  sample_id = colnames(counts),
  strain = metadata$strain,
  batch = metadata$batch,
  library_size = colSums(counts),
  detected_genes = colSums(counts > 0)
)

write.csv(
  sample_summary,
  file.path(outdir, "bottomly_sample_summary.csv"),
  row.names = FALSE
)

# 9. Publication-quality batch distribution plot
png(
  file.path(figdir, "bottomly_strain_by_batch.png"),
  width = 2400,
  height = 1600,
  res = 300
)

par(mar = c(5, 5, 4, 2))

barplot(
  batch_table,
  beside = TRUE,
  col = c("#0072B2", "#E69F00"),
  border = NA,
  ylim = c(0, 6),
  xlab = "Sequencing batch",
  ylab = "Number of biological samples",
  main = "Bottomly dataset: strain-by-batch distribution",
  legend.text = rownames(batch_table),
  args.legend = list(
    x = "topright",
    bty = "n"
  )
)

dev.off()

# 10. Record computational provenance
writeLines(
  capture.output(sessionInfo()),
  file.path(outdir, "bottomly_validation_sessionInfo.txt")
)

# 11. Print validation results
cat("\n===== DATASET SUMMARY =====\n")
print(dataset_summary, row.names = FALSE)

cat("\n===== STRAIN-BY-BATCH TABLE =====\n")
print(batch_table)

cat("\n===== DESIGN MATRIX AUDIT =====\n")
print(design_audit, row.names = FALSE)

cat("\n===== VALIDATION COMPLETED =====\n")
cat("Tables:", outdir, "\n")
cat("Figures:", figdir, "\n")
