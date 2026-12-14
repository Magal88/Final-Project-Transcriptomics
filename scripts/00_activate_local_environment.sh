#!/usr/bin/env bash

PROJECT_ROOT="$HOME/Bioinformatics/BINF-6430/Final-Project-Transcriptomics"

export R_PROFILE_USER="$PROJECT_ROOT/config/local.Rprofile"

export R_LIBS_USER="$HOME/R/binf6430-library:$HOME/R/srebf2-library"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "BINF-6430 local environment activated."

Rscript -e 'print(.libPaths())'

