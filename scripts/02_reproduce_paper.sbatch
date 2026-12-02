#!/bin/bash
#SBATCH --job-name=reproduce
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/eisik.m/rnaseq-de-benchmark/logs/02_reproduce_%j.out

module load R/4.4.1
cd /scratch/eisik.m/rnaseq-de-benchmark
Rscript scripts/02_reproduce_paper.R
