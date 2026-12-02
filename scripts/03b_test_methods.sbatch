#!/bin/bash
#SBATCH --job-name=test_methods
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/eisik.m/rnaseq-de-benchmark/logs/03b_test_methods_%j.out

module load R/4.4.1
cd /scratch/eisik.m/rnaseq-de-benchmark
Rscript scripts/03b_test_methods.R
