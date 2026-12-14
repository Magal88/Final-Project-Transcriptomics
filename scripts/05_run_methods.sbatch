#!/bin/bash
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 05_run_methods.sbatch
# === BINF-6430 ACADEMIC HEADER END ===
#SBATCH --job-name=sim_methods
#SBATCH --partition=short
#SBATCH --array=1-750%60
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/eisik.m/rnaseq-de-benchmark/logs/05_%A_%a.out

module load R/4.4.1
cd /scratch/eisik.m/rnaseq-de-benchmark
Rscript scripts/05_run_methods.R
