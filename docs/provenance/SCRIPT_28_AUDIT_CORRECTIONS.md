# Script 28: Numerical Audit Corrections

## Initial audit

- Simulation datasets: 750
- Statistical evaluations: 4152
- Checkpoints: 1038
- Metric checks: 53976
- Failed AUROC checks: 9
- Failed pooled Monte Carlo checks: 16
- Required audit failures: 18

## Root causes

1. The independent audit initially used negative raw
   p-values for AUROC ranking, whereas the production
   implementations used negative log-transformed
   p-values with numerical clipping.

2. Script 27B used 1.96 as the pooled normal confidence
   interval multiplier, whereas the initial audit used
   qnorm(0.975).

## Corrective actions

- Matched the documented production AUROC convention.
- Used analysis-specific confidence interval multipliers.
- Retained the numerical tolerance of 1e-9.
- Preserved the original production results.
- Preserved the initial audit failure records locally.
- No differential expression models were refitted.

## Final audit

- Status: PASS
- Metric checks: 53976
- Failed metric checks: 0
- Pooled Monte Carlo estimates verified: 44
- Checkpoints audited: 1038
- Required audit failures: 0
- Recorded model-fitting warnings: 0
- Runtime: 87.75 seconds
- Exit status: 0

## Scope

The audit establishes internal computational consistency.
It does not establish independent biological validity or
complete clean-environment computational reproducibility.
