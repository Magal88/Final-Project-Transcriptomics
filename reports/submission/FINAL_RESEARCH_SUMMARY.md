# Final Research Project Summary

## Course and authors

BINF-6430 Transcriptomics
Northeastern University

Magali Eisik and Md Tariqul Islam

## Research title

Beyond Independence: Reproduction and Critical
Re-evaluation of RNA-seq Differential Expression Methods
Under Alternative Simulation Designs and Batch Confounding

## Computational coverage

- 750 simulation datasets
- 450 negative binomial simulations
- 300 empirical count-based simulations
- 3,000 original benchmark evaluations
- 1,152 batch-adjusted evaluations
- 4,152 total production simulation evaluations
- 1,038 verified checkpoints
- 53,976 independently reconstructed metric checks
- 44 verified pooled Monte Carlo estimates
- Zero required audit failures

## Primary benchmark results

Equal weighting across 15 simulation scenarios:

| Method | Empirical FDR | Overall power | AUROC |
|---|---:|---:|---:|
| DESeq2 | 7.08% | 51.98% | 0.8757 |
| edgeR GLM-LRT | 8.84% | 55.07% | 0.8857 |
| edgeR QL | 5.46% | 50.97% | 0.8840 |
| limma-voom | 4.72% | 49.20% | 0.8789 |

The pooled Monte Carlo intervals for edgeR QL and
limma-voom include the nominal 5% FDR threshold.
This does not establish universal FDR control.

## Paired batch-adjustment sensitivity

Of 300 empirical datasets, 288 supported identifiable
batch-adjusted designs and 12 were rank deficient.

Equal-scenario-weighted changes after adjustment:

| Method | FDR change (pp) | Power change (pp) |
|---|---:|---:|
| DESeq2 | -0.22 | -2.86 |
| edgeR GLM-LRT | +3.37 | +2.24 |
| edgeR QL | +2.28 | +2.08 |
| limma-voom | +2.78 | +2.96 |

The DESeq2 FDR change was inconclusive under its
nominal 95% Monte Carlo interval.

The other three methods exhibited increased pooled
FDR and overall power after adjustment.

All four methods exhibited small decreases in pooled
AUROC under their available-score definitions.

## Extreme false discovery events

Among the 288 eligible empirical datasets:

- Method-level FDP > 50% events decreased from 31 to 17.
- Datasets with at least one extreme method decreased
  from 10 to 9.
- Seven dataset-level extreme events resolved.
- Six new dataset-level extreme events appeared.
- Three persisted.

Method-level events are correlated within datasets.

## Conclusion

No single differential expression method dominated
all performance criteria.

Batch adjustment did not consistently improve
simulation-based performance. Its consequences depended
on method, sample size, experimental design and the
underlying simulation framework.

## Limitations

- Empirical truth is defined by injected DE labels.
- Baseline biological differences may remain.
- Simulation frameworks differ in multiple properties.
- Monte Carlo uncertainty is conditional on the simulator
  and reference calibration data.
- Confidence intervals are nominal and not adjusted
  for multiplicity.
- Rank-deficient designs cannot identify separate
  batch and treatment coefficients.
- Internal computational consistency is not equivalent
  to independent biological validation.
- A complete clean-environment rerun was not performed.
- Visual figure inspection and collaborator approval
  remain separate requirements.
