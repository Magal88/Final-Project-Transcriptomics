# RNA-seq risk extension (script 07)
Extract the ZIP and run from the directory containing scripts, results and data.

    Rscript -e 'install.packages(c("glmnet","rpart"), repos="https://cloud.r-project.org")'
    Rscript scripts/07_risk_analysis.R
    Rscript scripts/audit.R

The folder is self-contained. To integrate with rnaseq-methods-reproducibility-main, copy scripts/07_risk_analysis.R and data/risk into the corresponding folders and keep the original results/sample_metadata.csv. The script writes results/risk, replacing prior outputs of script 07 only. Scripts 01–06 are unchanged and are not required.

## Input provenance
The uploaded repository supplied results/sample_metadata.csv. Its 21 real samples are used for design diagnostics only. No real-data FDP is inferred.
Simulation tables came from https://github.com/mtariqi/Final-Project-Transcriptomics/tree/1c848947457d4d9d5b10c20fede9071284bbf6d7/tables/reviewer_validation/ in simulation_realism/production and simulation_benchmark/production. The code checks reported FDP against FP and calls. It does not refit DE models.

## Reading results/risk
Start with summary.csv (mean across ten repeats), matrix.csv (observed rates), alerts.csv and figures.pdf. The event is any unadjusted method with injected-label FDP > 0.50. The above25 sensitivity uses > 0.25. AP is average precision. Lower Brier scores are better. Baseline prevalence can differ slightly between folds. Calibration coefficients for the baseline are omitted. Each heldout file has one prediction per dataset per repeat. The risk bands use averaged held-out ridge probabilities below 5%, 5% to below 15%, and at least 15%. These exploratory thresholds require independent validation. The oracle analysis includes unavailable simulation truth. Bootstrap root frequencies use fixed full-sample tuning. Repeats share datasets and do not provide independent confidence intervals.

Binary squared-error CART uses rpart with ANOVA splitting to estimate event probabilities. Its loss is proportional to binary Gini impurity. Its complexity parameter is relative to root loss. Ridge uses glmnet with stratified four-fold inner validation and lambda.1se based on deviance. TV-only uses a constant padding column ignored by glmnet. Summary ranges measure resampling variability. Calibration is exploratory. TV groups use right-closed thirds with rounding tolerance 1e-12. audit.log records the output checks.

## Interpretation and verification
The five model summaries use the same S2 reference pool. Observed 12/12 events in the highest ridge band do not imply certainty on new data. Of the 22 events, 10 were missed at the 15% threshold. The oracle sensitivity requires labels unavailable for biological inference. See results/risk/calibration.csv for probability reliability and results/risk/matrix.csv for observed denominators. Figures 8–10 are in results/risk/figures.pdf. The displayed tree is descriptive. The 53,976 original checks do not include this extension.

Run from this directory in a working copy. Before rerunning, verify the distributed files with sha256sum -c SHA256SUMS. Regenerated PDFs can have different creation metadata. The primary model and TV-only model use four inner folds for ridge selection. Rscript scripts/audit.R recomputes metrics from the saved predictions without fitting the DE methods.

## Rerun checks and sparse events
A fresh output directory reproduced the five held-out CSVs exactly and the three PDF pages pixel for pixel. Relative to the earlier summary regenerated from rounded CSVs, the maximum absolute numeric difference was below 2e-14. The summary here uses the fresh run. A diagnostic rerun of the full-rank sensitivity recorded 200 glmnet warnings that one class contained fewer than eight observations. Only ten events remain across 288 full-rank datasets, leaving six positive training cases per inner fit. Interpret that sensitivity with caution. The primary analysis retains all 22 events. No original DE fits were regenerated.
