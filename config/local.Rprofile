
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

