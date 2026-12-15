#!/bin/bash
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 03b_test_methods.sbatch
# === BINF-6430 ACADEMIC HEADER END ===
#SBATCH --job-name=test_methods
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/eisik.m/rnaseq-de-benchmark/logs/03b_test_methods_%j.out

module load R/4.4.1
cd /scratch/eisik.m/rnaseq-de-benchmark
Rscript scripts/03b_test_methods.R
