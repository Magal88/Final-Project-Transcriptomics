# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : local.Rprofile
# === BINF-6430 ACADEMIC HEADER END ===

# BINF-6430 local computational environment

project_lib <- path.expand("~/R/binf6430-library")
shared_lib <- path.expand("~/R/srebf2-library")

dir.create(
  project_lib,
  recursive = TRUE,
  showWarnings = FALSE
)

.libPaths(unique(c(
  project_lib,
  shared_lib,
  .libPaths()
)))

options(
  repos = c(CRAN = "https://cloud.r-project.org"),
  timeout = 1800,
  Ncpus = 1L
)

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

