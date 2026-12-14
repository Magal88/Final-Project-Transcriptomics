#!/usr/bin/env bash
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 00_activate_local_environment.sh
# === BINF-6430 ACADEMIC HEADER END ===

PROJECT_ROOT="$HOME/Bioinformatics/BINF-6430/Final-Project-Transcriptomics"

export R_PROFILE_USER="$PROJECT_ROOT/config/local.Rprofile"

export R_LIBS_USER="$HOME/R/binf6430-library:$HOME/R/srebf2-library"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "BINF-6430 local environment activated."

Rscript -e 'print(.libPaths())'

