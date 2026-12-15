# Final Reproducibility Audit

**Course:** BINF-6430 Transcriptomics

**Authors:** Magali Eisik and Md Tariqul Islam

**Institution:** Northeastern University

**Audit status:** PASS

## Computational coverage

- Simulation datasets: 750
- Original evaluations: 3000
- Adjusted evaluations: 1152
- Total evaluations: 4152
- Checkpoints audited: 1038
- Gene-level metric checks: 53976
- Failed metric checks: 0
- Pooled Monte Carlo estimates: 44
- Required audit failures: 0
- Runtime in seconds: 87.75

## Audit scope

Existing simulation inputs and stored gene-level results were independently checked without refitting differential expression models.

The audit verifies internal computational consistency and does not constitute independent biological validation.

## Limitations

- Empirical simulation truth is defined by injected differential expression labels.
- Monte Carlo uncertainty is conditional on the reference data and simulation procedure.
- Publication files were inventoried and hashed; visual quality requires separate inspection.
- Checkpoint script checksums were compared against the current analysis scripts.
- Recorded package versions are inventoried; a clean-environment rerun was not performed.

## Detailed audit tables

`tables/reviewer_validation/final_audit/`
