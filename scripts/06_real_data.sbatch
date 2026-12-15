#!/bin/bash
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 06_real_data.sbatch
# === BINF-6430 ACADEMIC HEADER END ===
#SBATCH --job-name=real_data
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=logs/06_real_data_%j.out

module load R/4.4.1
cd /scratch/eisik.m/rnaseq-de-benchmark
Rscript scripts/06_real_data.R
