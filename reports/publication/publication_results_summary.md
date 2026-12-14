# Publication Results Summary

## Production benchmark

- Simulation datasets: 750
- Method evaluations: 3000
- Successful evaluations: 3000

| Method | Empirical FDR | Overall TPR | AUROC |
|---|---:|---:|---:|
| DESeq2 | 7.08% | 51.98% | 0.8757 |
| edgeR_GLM_LRT | 8.84% | 55.07% | 0.8857 |
| edgeR_QL | 5.46% | 50.97% | 0.8840 |
| limma_voom | 4.72% | 49.20% | 0.8789 |

## Extreme FDP investigation

- Datasets with any FDP > 50%: 22
- Maximum observed FDP: 90.81%
- Datasets with multiple methods above 50% FDP: 19
- Datasets with all four methods above 50% FDP: 11
- Rank-deficient S2 designs: 12

## Interpretation limitations

- Pooled performance is conditional on the chosen scenario mixture.
- Monte Carlo intervals do not represent population-level biological uncertainty.
- S1 and S2 differ in more than gene-gene dependence.
- S2 ground truth identifies injected rather than all observed group effects.
- Exploratory associations are not causal effects.
- Batch-adjusted S2 sensitivity analysis is not included in this script.
