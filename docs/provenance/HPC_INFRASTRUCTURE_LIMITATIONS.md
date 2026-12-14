# HPC Infrastructure Limitations

## Project information

- Course: BINF-6430 - Transcriptomics
- University: Northeastern University
- Authors: Magali Eisik and Md Tariqul Islam
- Date documented: December 14, 2026

## Infrastructure incident

Northeastern University Research Computing reported emergency
maintenance associated with a cooling failure at the MGHPCC
data center.

The notification stated that Explorer's power consumption
needed to be reduced by at least 50% beginning December 12,
2026, with reduced compute capacity and possible job
interruptions.

An RStudio interactive session submitted on December 14,
2026 remained queued at the time of observation.

## Original HPC analyses

Magali Eisik executed the original computational benchmarking
workflow using Explorer HPC and uploaded project deliverables
to the collaborative GitHub repository.

Historical simulation summary tables remain available.

## Local computational mitigation

Md Tariqul Islam established an independent local Ubuntu
computational environment for reviewer-driven validation.

Hardware:

- Intel Core i7-4770
- Four physical CPU cores
- Eight logical CPU threads
- Approximately 15 GiB usable RAM
- NVMe solid-state storage

Software:

- Ubuntu 26.04
- R 4.6.2
- Bioconductor 3.24

Thread configuration:

- OMP_NUM_THREADS=1
- OPENBLAS_NUM_THREADS=1
- MKL_NUM_THREADS=1

## Completed local analyses

- Bottomly dataset and experimental design validation
- Batch-adjusted differential expression analysis
- DESeq2 independent-filtering sensitivity
- limma-voom residual variance diagnostics
- Moderated standard-error comparisons
- DESeq2 negative-binomial dispersion diagnostics
- Wald standard-error comparisons
- Cook's distance and missing p-value investigations

## Outstanding limitations

Original replicate-level simulation RDS files were not
available in the local working environment.

Historical simulation summaries are preserved but cannot
replace replicate-level results for Monte Carlo uncertainty
estimation and paired performance comparisons.

Any newly generated local simulation results will be
documented separately from the original HPC results.

## Evidence

Northeastern University Research Computing emergency
maintenance notification, observed through Explorer
Open OnDemand on December 14, 2026.

