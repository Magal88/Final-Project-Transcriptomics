# Reviewer revision V2 — audit status
This branch is separated from `main` so historical results remain unchanged.

## Current source audit
- S1: independent negative-binomial counts, based on DBA/2J parameters; fixed ±1 log2 fold changes.
- S2: within-strain real-count binomial thinning; continuous normally distributed log2 fold changes. It is **not** a controlled experiment isolating gene correlation.
- The *modern* `05_run_methods.R` correctly uses FDP = 0 for zero discoveries; the original historical script did not.
- Existing `TPR` is power **conditional on surviving the count filter**, not necessarily overall power.
- baySeq runs only for the first 10 simulation replicates per scenario; other methods are planned for 50.
- NOISeq's `1 - probability` is not a BH-adjusted p-value; its threshold must be described correctly.
- `DESeq2_apeglm` changes fold-change estimates, not the DESeq2 test.
- For batch adjustment, check design-matrix rank; in a perfectly confounded setting, effects are non-identifiable.
- The output of `null_comparisons.csv` contains missing dearseq results: missing ≠ zero.
- The spider scores are normalized descriptive choices, not statistical hypothesis tests.

## First reproducible action
```bash
cd /scratch/eisik.m/rnaseq-de-benchmark
Rscript scripts/16_reviewer_validation.R "$PWD"
```
Results are written to `tables/reviewer_validation/`. No results have been rerun or verified on HPC yet.

## Before finalizing manuscript
1. Verify exact software versions, packages, input matrix provenance and filters.
2. Report all attempted/successful/failed replicates, MCSE and uncertainty.
3. Reconsider comparison of S1/S2 due to different marginal distributions and effect sizes.
4. Verify EBSeq and NOISeq decision rules and the compatibility patch in A1.
5. Validate S2 thinning, batch mix, and normalized correlation diagnostics.
6. Compute overall power from original truth labels and gene IDs if needed.
7. Move primary figures into Results and revise all claims based on verified outputs.
8. Do not label paired differences significant without paired replicate-level uncertainty and design justification.
