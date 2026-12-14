#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 18_batch_adjusted_DE.R
# === BINF-6430 ACADEMIC HEADER END ===

# ============================================================
# BINF-6430 Final Project: Reviewer Revision V2
# Bottomly batch-adjusted differential expression analysis
#
# Authors: Md Tariqul Islam and Magali Eisik
# Northeastern University
# ============================================================

options(
  stringsAsFactors = FALSE,
  timeout = 1800
)

set.seed(6430)

# ------------------------------------------------------------
# 1. Environment
# ------------------------------------------------------------

.libPaths(unique(c(
  path.expand("~/R/binf6430-library"),
  path.expand("~/R/srebf2-library"),
  .libPaths()
)))

required <- c(
  "DESeq2",
  "edgeR",
  "limma",
  "ggplot2",
  "BiocParallel"
)

missing <- required[
  !vapply(
    required,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing) > 0L) {
  stop(
    "Missing packages: ",
    paste(missing, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(ggplot2)
})

BiocParallel::register(
  BiocParallel::SerialParam()
)

alpha <- 0.05

table_dir <- "tables/reviewer_validation/batch_DE"
figure_dir <- "figures/reviewer_validation/batch_DE"
result_dir <- "data/processed/reviewer_validation/batch_DE"

for (d in c(table_dir, figure_dir, result_dir)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ------------------------------------------------------------
# 2. Load validated Bottomly data
# ------------------------------------------------------------

input_file <- "data/processed/bottomly_filtered.rds"

stopifnot(file.exists(input_file))

obj <- readRDS(input_file)

counts <- as.matrix(obj$counts)
metadata <- as.data.frame(obj$pheno)

stopifnot(
  identical(colnames(counts), rownames(metadata)),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts)),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == round(counts)),
  all(rowSums(counts) >= 10),
  all(colSums(counts) > 0),
  ncol(counts) == 21L,
  nrow(counts) == 11870L
)

storage.mode(counts) <- "integer"

# Use syntactically safe factor levels.
# Positive log2FC = DBA/2J relative to C57BL/6J.

metadata$strain <- factor(
  metadata$strain,
  levels = c("C57BL/6J", "DBA/2J"),
  labels = c("B6", "D2")
)

metadata$batch <- factor(
  metadata$experiment.number
)

stopifnot(
  !anyNA(metadata$strain),
  !anyNA(metadata$batch),
  nlevels(metadata$strain) == 2L,
  nlevels(metadata$batch) == 3L
)

cat("\n===== INPUT DATA =====\n")
cat("Genes:", nrow(counts), "\n")
cat("Samples:", ncol(counts), "\n")

print(table(metadata$strain, metadata$batch))

# ------------------------------------------------------------
# 3. Define statistical models
# ------------------------------------------------------------

formulas <- list(
  Unadjusted = ~ strain,
  Adjusted = ~ batch + strain
)

designs <- lapply(
  formulas,
  model.matrix,
  data = metadata
)

for (nm in names(designs)) {

  X <- designs[[nm]]

  stopifnot(
    qr(X)$rank == ncol(X),
    "strainD2" %in% colnames(X)
  )

  cat(
    "\nModel:", nm,
    "\nRank:", qr(X)$rank,
    "\nResidual df:", nrow(X) - qr(X)$rank,
    "\n"
  )
}

# ------------------------------------------------------------
# 4. Standardize method outputs
# ------------------------------------------------------------

standardize <- function(
    gene, logFC, pvalue, padj,
    method, model) {

  out <- data.frame(
    gene = as.character(gene),
    log2FC = as.numeric(logFC),
    pvalue = as.numeric(pvalue),
    padj = as.numeric(padj),
    method = method,
    model = model
  )

  stopifnot(
    !anyDuplicated(out$gene),
    setequal(out$gene, rownames(counts))
  )

  out <- out[
    match(rownames(counts), out$gene),
    ,
    drop = FALSE
  ]

  out$tested <- is.finite(out$pvalue)

  out$eligible <- is.finite(out$padj)

  out$significant <- ifelse(
    out$eligible,
    out$padj <= alpha,
    NA
  )

  out
}

# ------------------------------------------------------------
# 5. DESeq2
# ------------------------------------------------------------

run_deseq2 <- function(model_name) {

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = formulas[[model_name]]
  )

  dds <- DESeq2::DESeq(
    dds,
    quiet = TRUE,
    parallel = FALSE
  )

  res <- DESeq2::results(
    dds,
    contrast = c("strain", "D2", "B6"),
    alpha = alpha,
    independentFiltering = TRUE
  )

  out <- standardize(
    gene = rownames(res),
    logFC = res$log2FoldChange,
    pvalue = res$pvalue,
    padj = res$padj,
    method = "DESeq2",
    model = model_name
  )

  # Sensitivity analysis without independent filtering.

  res_no_if <- DESeq2::results(
    dds,
    contrast = c("strain", "D2", "B6"),
    alpha = alpha,
    independentFiltering = FALSE
  )

  out$padj_no_independent_filtering <-
    res_no_if$padj[
      match(out$gene, rownames(res_no_if))
    ]

  out
}

# ------------------------------------------------------------
# 6. edgeR and limma-voom
# ------------------------------------------------------------

make_edger <- function(model_name) {

  design <- designs[[model_name]]

  y <- edgeR::DGEList(counts = counts)

  # Modern edgeR API with backward compatibility.

  if ("normLibSizes" %in%
      getNamespaceExports("edgeR")) {

    y <- edgeR::normLibSizes(
      y,
      method = "TMM"
    )

  } else {

    y <- edgeR::calcNormFactors(
      y,
      method = "TMM"
    )
  }

  y
}

run_edger <- function(model_name, test) {

  design <- designs[[model_name]]

  coef_index <- match(
    "strainD2",
    colnames(design)
  )

  y <- make_edger(model_name)

  y <- edgeR::estimateDisp(
    y,
    design
  )

  if (test == "LRT") {

    fit <- edgeR::glmFit(y, design)

    res <- edgeR::glmLRT(
      fit,
      coef = coef_index
    )

    method_name <- "edgeR_GLM_LRT"

  } else {

    fit <- edgeR::glmQLFit(
      y,
      design
    )

    res <- edgeR::glmQLFTest(
      fit,
      coef = coef_index
    )

    method_name <- "edgeR_QL"
  }

  tab <- res$table

  standardize(
    gene = rownames(tab),
    logFC = tab$logFC,
    pvalue = tab$PValue,
    padj = p.adjust(
      tab$PValue,
      method = "BH"
    ),
    method = method_name,
    model = model_name
  )
}

run_voom <- function(model_name) {

  design <- designs[[model_name]]

  coef_index <- match(
    "strainD2",
    colnames(design)
  )

  y <- make_edger(model_name)

  v <- limma::voom(
    y,
    design,
    plot = FALSE
  )

  fit <- limma::lmFit(v, design)
  fit <- limma::eBayes(fit)

  tab <- limma::topTable(
    fit,
    coef = coef_index,
    number = Inf,
    sort.by = "none",
    adjust.method = "BH"
  )

  standardize(
    gene = rownames(tab),
    logFC = tab$logFC,
    pvalue = tab$P.Value,
    padj = tab$adj.P.Val,
    method = "limma_voom",
    model = model_name
  )
}

# ------------------------------------------------------------
# 7. Execute all eight analyses
# ------------------------------------------------------------

methods <- list(
  DESeq2 = run_deseq2,

  edgeR_GLM_LRT = function(m) {
    run_edger(m, "LRT")
  },

  edgeR_QL = function(m) {
    run_edger(m, "QL")
  },

  limma_voom = run_voom
)

all_results <- list()
execution_log <- list()

for (model_name in names(formulas)) {

  for (method_name in names(methods)) {

    key <- paste(
      method_name,
      model_name,
      sep = "__"
    )

    cat("\nRunning:", key, "\n")

    start <- proc.time()[["elapsed"]]

    result <- tryCatch(
      methods[[method_name]](model_name),
      error = function(e) e
    )

    elapsed <- proc.time()[["elapsed"]] - start

    failed <- inherits(result, "error")

    execution_log[[key]] <- data.frame(
      method = method_name,
      model = model_name,
      success = !failed,
      seconds = elapsed,
      error = if (failed)
        conditionMessage(result) else ""
    )

    if (failed) {

      cat(
        "FAILED:",
        conditionMessage(result),
        "\n"
      )

      next
    }

    all_results[[key]] <- result

    write.csv(
      result,
      file.path(
        table_dir,
        paste0(key, ".csv")
      ),
      row.names = FALSE
    )

    saveRDS(
      result,
      file.path(
        result_dir,
        paste0(key, ".rds")
      )
    )

    cat(
      "Completed:",
      sum(result$significant, na.rm = TRUE),
      "significant genes;",
      round(elapsed, 2),
      "seconds\n"
    )
  }
}

execution_log <- do.call(
  rbind,
  execution_log
)

write.csv(
  execution_log,
  file.path(table_dir, "execution_log.csv"),
  row.names = FALSE
)

if (length(all_results) != 8L) {
  stop(
    "One or more analyses failed. ",
    "Inspect execution_log.csv."
  )
}

saveRDS(
  all_results,
  file.path(result_dir, "all_DE_results.rds")
)

# ------------------------------------------------------------
# 8. Discovery summary
# ------------------------------------------------------------

summary_table <- do.call(
  rbind,
  lapply(all_results, function(x) {

    sig <- !is.na(x$significant) &
      x$significant

    data.frame(
      method = x$method[1],
      model = x$model[1],
      input_genes = nrow(x),
      tested_genes = sum(x$tested),
      eligible_genes = sum(x$eligible),
      unavailable_pvalues = sum(!x$tested),
      unavailable_padj = sum(!x$eligible),
      significant = sum(sig),
      upregulated = sum(
        sig & x$log2FC > 0,
        na.rm = TRUE
      ),
      downregulated = sum(
        sig & x$log2FC < 0,
        na.rm = TRUE
      )
    )
  })
)

rownames(summary_table) <- NULL

write.csv(
  summary_table,
  file.path(table_dir, "DE_discovery_summary.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. Compare adjusted and unadjusted results
# ------------------------------------------------------------

comparisons <- list()
transitions <- list()

for (method_name in names(methods)) {

  u <- all_results[[
    paste0(method_name, "__Unadjusted")
  ]]

  a <- all_results[[
    paste0(method_name, "__Adjusted")
  ]]

  stopifnot(identical(u$gene, a$gene))

  u_sig <- u$gene[
    which(u$significant %in% TRUE)
  ]

  a_sig <- a$gene[
    which(a$significant %in% TRUE)
  ]

  common <- intersect(u_sig, a_sig)
  combined <- union(u_sig, a_sig)

  finite_fc <- is.finite(u$log2FC) &
    is.finite(a$log2FC)

  common_eligible <- u$eligible & a$eligible

  state <- function(x) {
    ifelse(
      is.na(x$significant),
      "Unavailable",
      ifelse(
        x$significant,
        "Significant",
        "Not_significant"
      )
    )
  }

  u_state <- state(u)
  a_state <- state(a)

  comparisons[[method_name]] <- data.frame(
    method = method_name,
    unadjusted_DEGs = length(u_sig),
    adjusted_DEGs = length(a_sig),
    shared_DEGs = length(common),
    adjusted_only_calls = length(
      setdiff(a_sig, u_sig)
    ),
    unadjusted_only_calls = length(
      setdiff(u_sig, a_sig)
    ),
    common_eligible_genes = sum(common_eligible),

    gained_significance = sum(
      u_state == "Not_significant" &
      a_state == "Significant"
    ),

    lost_significance = sum(
      u_state == "Significant" &
      a_state == "Not_significant"
    ),

    jaccard = if (length(combined) > 0)
      length(common) / length(combined)
      else NA_real_,

    log2FC_Pearson = cor(
      u$log2FC[finite_fc],
      a$log2FC[finite_fc],
      method = "pearson"
    ),

    log2FC_Spearman = cor(
      u$log2FC[finite_fc],
      a$log2FC[finite_fc],
      method = "spearman"
    ),

    median_absolute_log2FC_change = median(
      abs(
        a$log2FC[finite_fc] -
        u$log2FC[finite_fc]
      )
    ),

    percentage_change_DEGs =
      if (length(u_sig) > 0)
        100 * (
          length(a_sig) - length(u_sig)
        ) / length(u_sig)
      else NA_real_
  )

  transitions[[method_name]] <- data.frame(
    gene = u$gene,
    method = method_name,
    unadjusted_log2FC = u$log2FC,
    adjusted_log2FC = a$log2FC,
    unadjusted_padj = u$padj,
    adjusted_padj = a$padj,
    unadjusted_status = u_state,
    adjusted_status = a_state,
    delta_log2FC = a$log2FC - u$log2FC
  )
}

comparison_table <- do.call(
  rbind,
  comparisons
)

rownames(comparison_table) <- NULL

transition_table <- do.call(
  rbind,
  transitions
)

write.csv(
  comparison_table,
  file.path(table_dir, "batch_effect_comparison.csv"),
  row.names = FALSE
)

write.csv(
  transition_table,
  file.path(table_dir, "gene_significance_transitions.csv"),
  row.names = FALSE
)

transition_counts <- as.data.frame(
  with(
    transition_table,
    table(
      method,
      unadjusted_status,
      adjusted_status
    )
  )
)

write.csv(
  transition_counts,
  file.path(table_dir, "significance_transition_counts.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. Cross-method Jaccard matrices
# ------------------------------------------------------------

for (model_name in names(formulas)) {

  gene_sets <- lapply(
    names(methods),
    function(m) {

      x <- all_results[[
        paste(m, model_name, sep = "__")
      ]]

      x$gene[which(x$significant %in% TRUE)]
    }
  )

  names(gene_sets) <- names(methods)

  J <- matrix(
    NA_real_,
    nrow = length(gene_sets),
    ncol = length(gene_sets),
    dimnames = list(
      names(gene_sets),
      names(gene_sets)
    )
  )

  for (i in seq_along(gene_sets)) {

    for (j in seq_along(gene_sets)) {

      U <- union(
        gene_sets[[i]],
        gene_sets[[j]]
      )

      I <- intersect(
        gene_sets[[i]],
        gene_sets[[j]]
      )

      J[i, j] <- if (length(U) > 0)
        length(I) / length(U)
        else NA_real_
    }
  }

  write.csv(
    J,
    file.path(
      table_dir,
      paste0("Jaccard_", model_name, ".csv")
    )
  )
}

# ------------------------------------------------------------
# 11. DESeq2 independent-filtering sensitivity
# ------------------------------------------------------------

if_summary <- do.call(
  rbind,
  lapply(names(formulas), function(m) {

    x <- all_results[[
      paste0("DESeq2__", m)
    ]]

    data.frame(
      model = m,
      independent_filtering_DEGs =
        sum(x$significant, na.rm = TRUE),
      no_independent_filtering_DEGs =
        sum(
          x$padj_no_independent_filtering <= alpha,
          na.rm = TRUE
        ),
      eligible_with_filtering =
        sum(is.finite(x$padj)),
      eligible_without_filtering =
        sum(is.finite(
          x$padj_no_independent_filtering
        ))
    )
  })
)

write.csv(
  if_summary,
  file.path(
    table_dir,
    "DESeq2_filtering_sensitivity.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. Publication-quality figures
# ------------------------------------------------------------

theme_set(
  theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "top",
      axis.text.x = element_text(
        angle = 20,
        hjust = 1
      )
    )
)

model_colors <- c(
  Unadjusted = "#4477AA",
  Adjusted = "#228833"
)

save_figure <- function(
    plot, filename,
    width = 8,
    height = 5.5) {

  ggsave(
    file.path(
      figure_dir,
      paste0(filename, ".png")
    ),
    plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(
      figure_dir,
      paste0(filename, ".pdf")
    ),
    plot,
    width = width,
    height = height
  )
}

summary_table$model <- factor(
  summary_table$model,
  levels = c("Unadjusted", "Adjusted")
)

# Figure 1: DEG counts

p1 <- ggplot(
  summary_table,
  aes(
    x = method,
    y = significant,
    fill = model
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  geom_text(
    aes(label = significant),
    position = position_dodge(width = 0.8),
    vjust = -0.4,
    size = 3.5
  ) +
  scale_fill_manual(values = model_colors) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    x = NULL,
    y = "Significant genes (BH FDR <= 0.05)",
    fill = "Model"
  )

save_figure(
  p1,
  "Figure_01_DEG_counts"
)

# Figure 2: Adjusted versus unadjusted log2FC

p2 <- ggplot(
  transition_table,
  aes(
    x = unadjusted_log2FC,
    y = adjusted_log2FC
  )
) +
  geom_point(
    alpha = 0.12,
    size = 0.55,
    color = "#4477AA",
    na.rm = TRUE
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "#AA3377"
  ) +
  facet_wrap(
    ~ method,
    ncol = 2
  ) +
  coord_equal() +
  labs(
    x = "Unadjusted log2 fold change",
    y = "Batch-adjusted log2 fold change"
  )

save_figure(
  p2,
  "Figure_02_log2FC_concordance",
  width = 9,
  height = 8
)

# Figure 3: Gene-list overlap

p3 <- ggplot(
  comparison_table,
  aes(
    x = method,
    y = jaccard
  )
) +
  geom_col(
    fill = "#4477AA",
    width = 0.65
  ) +
  geom_text(
    aes(label = sprintf("%.3f", jaccard)),
    vjust = -0.4
  ) +
  scale_y_continuous(
    limits = c(0, 1.1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = NULL,
    y = "Jaccard similarity"
  )

save_figure(
  p3,
  "Figure_03_Jaccard_similarity"
)

# Figure 4: Changes in discovery membership

membership <- rbind(

  data.frame(
    method = comparison_table$method,
    category = "Shared",
    genes = comparison_table$shared_DEGs
  ),

  data.frame(
    method = comparison_table$method,
    category = "Adjusted only",
    genes = comparison_table$adjusted_only_calls
  ),

  data.frame(
    method = comparison_table$method,
    category = "Unadjusted only",
    genes = comparison_table$unadjusted_only_calls
  )
)

p4 <- ggplot(
  membership,
  aes(
    x = method,
    y = genes,
    fill = category
  )
) +
  geom_col(width = 0.7) +
  scale_fill_manual(
    values = c(
      "Shared" = "#999999",
      "Adjusted only" = "#228833",
      "Unadjusted only" = "#CC6677"
    )
  ) +
  labs(
    x = NULL,
    y = "Number of genes",
    fill = "Discovery membership"
  )

save_figure(
  p4,
  "Figure_04_discovery_membership"
)

# ------------------------------------------------------------
# 13. Computational provenance
# ------------------------------------------------------------

versions <- data.frame(
  package = c(
    "BH",
    "BiocParallel",
    "DESeq2",
    "edgeR",
    "limma",
    "ggplot2"
  )
)

versions$version <- vapply(
  versions$package,
  function(p) {
    as.character(packageVersion(p))
  },
  FUN.VALUE = character(1)
)

write.csv(
  versions,
  file.path(table_dir, "package_versions.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(table_dir, "sessionInfo.txt")
)

writeLines(
  capture.output(tools::md5sum(input_file)),
  file.path(table_dir, "input_checksum.txt")
)

writeLines(
  c(
    "Contrast: DBA/2J versus C57BL/6J",
    "Positive log2FC: higher expression in DBA/2J",
    "Gene filter: total raw counts >= 10",
    "Unadjusted design: ~ strain",
    "Adjusted design: ~ batch + strain",
    "Significance: BH-adjusted p-value <= 0.05",
    "DESeq2 independent filtering: TRUE",
    "DESeq2 Cook's distance handling: default",
    "edgeR and limma normalization: TMM",
    "Classical limma-voom retained for comparability",
    "Random seed: 6430"
  ),
  file.path(table_dir, "analysis_parameters.txt")
)

# ------------------------------------------------------------
# 14. Final report
# ------------------------------------------------------------

cat("\n===== EXECUTION SUMMARY =====\n")
print(execution_log, row.names = FALSE)

cat("\n===== DISCOVERY SUMMARY =====\n")
print(summary_table, row.names = FALSE)

cat("\n===== BATCH EFFECT COMPARISON =====\n")
print(comparison_table, row.names = FALSE)

cat("\n===== DESEQ2 FILTERING SENSITIVITY =====\n")
print(if_summary, row.names = FALSE)

cat("\n===== ANALYSIS COMPLETED SUCCESSFULLY =====\n")

cat("Tables:", table_dir, "\n")
cat("Figures:", figure_dir, "\n")
cat("RDS results:", result_dir, "\n")

