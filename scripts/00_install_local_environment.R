#!/usr/bin/env Rscript

options(
  repos = c(CRAN = "https://cloud.r-project.org"),
  timeout = 1200
)

user_lib <- Sys.getenv("R_LIBS_USER")

dir.create(
  user_lib,
  recursive = TRUE,
  showWarnings = FALSE
)

.libPaths(c(user_lib, .libPaths()))

# Conservative compilation parallelism
workers <- 2L

options(Ncpus = workers)

cran_packages <- c(
  "BiocManager",
  "ggplot2",
  "dplyr",
  "tidyr",
  "data.table",
  "pROC",
  "patchwork",
  "scales",
  "viridis",
  "renv",
  "jsonlite",
  "yaml",
  "digest"
)

missing <- cran_packages[
  !vapply(
    cran_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing) > 0) {

  install.packages(
    missing,
    dependencies = NA,
    Ncpus = workers,
    lib = user_lib
  )

}

status <- vapply(
  cran_packages,
  requireNamespace,
  quietly = TRUE,
  FUN.VALUE = logical(1)
)

print(status)

if (!all(status)) {
  stop(
    "Missing packages: ",
    paste(names(status)[!status], collapse = ", ")
  )
}

cat("\nCRAN package installation completed.\n")

