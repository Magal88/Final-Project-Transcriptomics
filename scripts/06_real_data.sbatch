#!/bin/bash
#SBATCH --job-name=real_data
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=logs/06_real_data_%j.out

module load R/4.4.1
cd /scratch/eisik.m/rnaseq-de-benchmark
Rscript scripts/06_real_data.R
