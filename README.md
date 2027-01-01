<div align="center">

# Beyond Independence
### Re-evaluating RNA-seq Differential Expression Methods

**Simulation realism · False discovery control · Batch confounding · Reproducible bioinformatics**

![Research banner](https://capsule-render.vercel.app/api?type=waving&color=0:123047,100:168A91&height=150&section=header&text=RNA-seq%20Benchmarking&fontColor=ffffff&fontSize=38&animation=fadeIn)

[![R](https://img.shields.io/badge/R-4.6.2-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-3.24-168A91)](https://bioconductor.org/)
[![Python](https://img.shields.io/badge/Python-3.14.4-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Linux](https://img.shields.io/badge/Ubuntu-26.04-E95420?logo=ubuntu&logoColor=white)](https://ubuntu.com/)
[![Audit](https://img.shields.io/badge/Recorded%20audit-PASS-228833)](tables/reviewer_validation/final_audit/audit_summary.csv)
[![Evaluations](https://img.shields.io/badge/Production%20evaluations-4152-123047)](reports/submission/FINAL_RESEARCH_SUMMARY.md)
[![Paper](https://img.shields.io/badge/Original%20study-Li%20et%20al.%202022-555555)](https://doi.org/10.1371/journal.pone.0264246)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25218835.svg)](https://doi.org/10.5281/zenodo.25218835)
**Magali Eisik · Md Tariqul Islam**  
Northeastern University | BINF-6430 Transcriptomics | Fall 2026  
Instructor: Dr. Oyeronke Ayansola

</div>

> **Research status:** Production analyses, internal consistency audit and archive verification completed. Scientific review and independent clean-environment reproduction remain outstanding. Badges describe recorded results, not a live CI service.

**Risk extension** · [Results](#s2-risk-analysis) · [Run the R code](#run-the-risk-analysis-in-r) · [Figures 8–10](#figure-8-probability-regression-tree) · [Reproduction checks](risk-analysis/audit.log)

## Contents

- [Overview](#overview)
- [Objectives and hypotheses](#objectives-and-hypotheses)
- [Data and experimental design](#data-and-experimental-design)
- [Methods](#methods)
- [Results](#results)
- [S2 risk analysis](#s2-risk-analysis)
- [Run the risk analysis in R](#run-the-risk-analysis-in-r)
- [Figures 1–10](#figure-gallery)
- [Supplementary figures SF1–SF7](#supplementary-figures)
- [Discussion](#discussion)
- [Limitations](#limitations)
- [Repository structure](#repository-structure)
- [Step-by-step workflow](#step-by-step-workflow)
- [Reproducibility and submission](#reproducibility-and-submission)
- [Conclusion](#conclusion)
- [References and citation](#references-and-citation)

## Overview

This BINF-6430 final project reproduces and extends [Li et al. (2022), *An evaluation of RNA-seq differential analysis methods*](https://doi.org/10.1371/journal.pone.0264246), using the Bottomly mouse RNA-seq dataset. The original course workflow and its historical HPC outputs are retained separately from the reviewer-oriented local extension. The extension compares four widely used differential expression (DE) methods under independent negative-binomial and empirical count-based simulations, explicitly quantifying uncertainty, filtering losses, batch identifiability and extreme false discovery events.

| Production datasets | Primary evaluations | Additional adjusted evaluations | Metric checks | Required audit failures |
|---:|---:|---:|---:|---:|
| 750 | 3,000 | 1,152 | 53,976 | 0 |

**Main finding:** No method dominates all criteria. Batch adjustment can increase power while worsening empirical FDR; identifiability is necessary but not sufficient for improved performance.

## Objectives and hypotheses

The following are retrospective analytical expectations, not preregistered confirmatory hypotheses.

| ID | Objective / expectation | Evidence and interpretation |
|---|---|---|
| H1 | Reproduce published real-data discovery counts approximately | Six of eight comparable historical methods were within 5%; exact equivalence was not established. |
| H2 | Increasing replication improves detection power | Supported descriptively within the simulated designs. |
| H3 | Empirical simulations produce more challenging FDR behavior than independent simulations | Supported descriptively; multiple simulator properties differ. |
| H4 | Batch adjustment improves real-data precision | Supported by residual variance and standard-error diagnostics, not biological truth. |
| H5 | Baseline and batch imbalance are associated with extreme FDP | Exploratory associations support this expectation; causality is not established. |
| H6 | Batch adjustment consistently improves simulation FDR and power | Not supported: three methods gain power but have higher pooled FDR. |
| H7 | Adjustment reduces extreme FDP events | Method-level counts decline, but dataset-level improvement is small and heterogeneous. |

## Data and experimental design

Bottomly et al. (2011) compared mouse striatal expression between C57BL/6J (B6) and DBA/2J (D2). The analyzed matrix contains 11,870 genes and 21 samples after the project input filter.

| Strain | Batch 4 | Batch 6 | Batch 7 | Total |
|---|---:|---:|---:|---:|
| B6 | 3 | 4 | 3 | 10 |
| D2 | 4 | 3 | 4 | 11 |
| Total | 7 | 7 | 7 | 21 |

| Framework | Replicates per group | Injected DE fractions | Scenarios | Datasets per scenario | Total |
|---|---|---|---:|---:|---:|
| S1: independent NB | 3, 6, 12 | 5%, 10%, 25% | 9 | 50 | 450 |
| S2: empirical counts | 3, 5 | 5%, 10%, 25% | 6 | 50 | 300 |
| Total | | | 15 | | 750 |

S1 samples 10,000 genes from a D2-calibrated negative-binomial model, with balanced injected log2 fold changes of ±1 and empirical library-size variation. S2 samples real D2 libraries without replacement, randomly allocates balanced groups and injects normally distributed log2 fold changes (SD 0.8) using binomial thinning. S2 preserves aspects of the empirical count structure but does not guarantee equality of baseline expression across groups. The injected truth is an operational benchmark, not complete biological truth.

## Methods

### Analysis architecture

```mermaid
flowchart TD
    A[Bottomly counts and metadata] --> B[Validate design and gene identifiers]
    B --> C[Real-data DE and precision diagnostics]
    B --> D[Calibrate S1 and S2]
    D --> E[Generate 750 datasets]
    E --> F[Common gene filter and four DE methods]
    F --> G[3000 primary evaluations]
    G --> H[Monte Carlo summaries and realism diagnostics]
    E --> I[S2 design rank audit]
    I --> J[288 eligible datasets]
    I --> K[12 rank-deficient exclusions]
    J --> L[1152 batch-adjusted evaluations]
    H --> M[Paired sensitivity and publication integration]
    L --> M
    C --> M
    M --> N[Checkpoint and metric audit]
    N --> O[Publication checksums and submission archive]
```

### Differential expression models

For count-based models, the negative-binomial variance is parameterized as $Var(Y)=\mu+\phi\mu^2$. A log-link model incorporates library normalization offsets and the group effect; adjusted models additionally include batch.

| Method | Normalization / model | Statistical inference |
|---|---|---|
| DESeq2 | Median-ratio size factors; NB GLM | Wald test, independent filtering and Cook's diagnostics |
| edgeR GLM-LRT | TMM; NB GLM | Likelihood ratio test |
| edgeR QL | TMM; NB quasi-likelihood GLM | Quasi-likelihood F-test |
| limma-voom | TMM; log-CPM with precision weights | Moderated t-test |

Common analysis filter: gene total count ≥10. Significance: BH-adjusted p-value ≤0.05 (method-specific eligibility rules retained). Primary simulation design: `~ group`; sensitivity design: `~ batch + group`. Real-data models use strain instead of group. A full-rank design and positive residual degrees of freedom are required for adjusted fits.

### Evaluation metrics

| Metric | Definition |
|---|---|
| FDP | FP / max(TP + FP, 1) |
| Empirical FDR | Mean FDP across simulation replicates |
| Conditional TPR | TP / retained injected DE genes |
| Overall TPR | TP / all injected DE genes before analysis filtering |
| Filtering loss | Removed injected DE genes / all injected DE genes |
| AUROC | Rank-based discrimination using available finite p-values, scored as −log10(max(p, machine minimum)) |
| MCSE | Replicate standard deviation / square root of replicate count |

Pooled means weight scenarios equally. For independent simulation draws within strata, the estimated pooled MCSE is $\sqrt{\sum_s w_s^2 MCSE_s^2}$. Approximate 95% pooled intervals use a normal critical value; scenario-level summaries use t-based intervals. Paired sensitivity differences are calculated on the same eligible dataset and method before pooling. Intervals are pointwise and not multiplicity-adjusted.

## Results

### 1. Real-data batch adjustment

| Method | Unadjusted DE | Adjusted DE | Shared | Increase | Jaccard |
|---|---:|---:|---:|---:|---:|
| DESeq2 | 1,311 | 1,943 | 1,305 | 48.21% | 0.670 |
| edgeR GLM-LRT | 1,307 | 2,088 | 1,307 | 59.76% | 0.626 |
| edgeR QL | 1,145 | 1,908 | 1,144 | 66.64% | 0.599 |
| limma-voom | 1,017 | 1,785 | 1,016 | 75.52% | 0.569 |

Median partial batch R² was approximately 0.250; median residual variance declined by 16.16% and median voom standard error by 10.99%. DESeq2 median dispersion declined by 22.29%. These observations support improved precision, not proven improvement in biological accuracy.

[Source table](tables/publication/Table_02_batch_adjustment.csv)

### 2. Primary simulation benchmark

Equal weighting across 15 scenarios; 750 datasets per method. Parentheses indicate approximate 95% Monte Carlo intervals for FDR and overall power.

| Method | Empirical FDR | Overall power | AUROC |
|---|---:|---:|---:|
| DESeq2 | 7.08% (6.31–7.84) | 51.98% (51.77–52.18) | 0.8757 |
| edgeR GLM-LRT | 8.84% (8.10–9.57) | **55.07%** (54.83–55.31) | **0.8857** |
| edgeR QL | 5.46% (4.81–6.11) | 50.97% (50.71–51.23) | 0.8840 |
| limma-voom | **4.72%** (4.07–5.36) | 49.20% (48.94–49.46) | 0.8789 |

The edgeR QL and limma-voom intervals include the nominal 5% FDR level; this is not proof of universal FDR control. The pooled estimand weights S1 at 60% and S2 at 40% because there are nine and six scenarios respectively.

[Full benchmark table](tables/publication/Table_03_benchmark_performance.csv)

### 3. Simulation realism and extreme FDP

| Diagnostic | S1 | S2 |
|---|---:|---:|
| Datasets | 450 | 300 |
| Any method FDP >25% | 0 | 37 |
| Any method FDP >50% | 0 | 22 |
| All four methods FDP >50% | 0 | 11 |
| Maximum observed FDP | 15.75% | 90.81% |

S2 retained greater residual dependence than S1. Baseline expression imbalance and batch allocation imbalance were positively associated with mean FDP across methods. These exploratory associations may reflect shared input structure and do not isolate causal mechanisms.

[Extreme FDP source](tables/publication/Table_05_extreme_FDP.csv)

### 4. Paired batch-adjustment sensitivity

Of 300 S2 datasets, 288 were eligible and 12 were rank deficient. The latter were excluded from paired adjusted comparisons, not from the original benchmark.

| n per group | DE fraction | Eligible | Excluded |
|---:|---:|---:|---:|
| 3 | 5% | 44 | 6 |
| 3 | 10% | 48 | 2 |
| 3 | 25% | 46 | 4 |
| 5 | 5% | 50 | 0 |
| 5 | 10% | 50 | 0 |
| 5 | 25% | 50 | 0 |
| Total | | 288 | 12 |

Equal weighting across six eligible scenarios; changes are adjusted minus unadjusted. FDR and power are percentage points (pp).

| Method | ΔFDR (95% MC interval), pp | ΔOverall power (95% MC interval), pp | ΔAUROC |
|---|---:|---:|---:|
| DESeq2 | −0.22 (−1.94, 1.49) | −2.86 (−3.68, −2.03) | −0.00993 |
| edgeR GLM-LRT | +3.37 (1.74, 5.00) | +2.24 (1.21, 3.27) | −0.00531 |
| edgeR QL | +2.28 (0.76, 3.80) | +2.08 (1.01, 3.14) | −0.00658 |
| limma-voom | +2.78 (1.20, 4.36) | +2.96 (1.87, 4.05) | −0.00400 |

The DESeq2 FDR change is inconclusive. All four pooled AUROC changes have nominal intervals below zero, subject to method-specific available-score definitions. The largest scenario-level FDR increase is approximately 8.01 pp for edgeR GLM-LRT at n=3 and 5% DE.

[Paired estimates](tables/publication/final_integration/Table_02_paired_batch_sensitivity.csv) · [Eligibility](tables/publication/final_integration/Table_03_design_eligibility.csv)

### 5. Extreme FDP transitions among eligible datasets

| Unit | Before | After |
|---|---:|---:|
| DESeq2 evaluations with FDP >50% | 10 | 3 |
| edgeR GLM-LRT | 10 | 9 |
| edgeR QL | 5 | 2 |
| limma-voom | 6 | 3 |
| Total method-level events | 31 | 17 |
| Datasets with any extreme method | 10 | 9 |
| Datasets with all four extreme | 5 | 2 |

Seven dataset-level events resolved, six appeared, three persisted and 272 remained non-extreme. Method-level events within a dataset are correlated. The 31-to-17 reduction is descriptive and must not be interpreted as 14 independent datasets rescued.

[Paired extreme-event table](tables/publication/final_integration/Table_04_extreme_FDP_events.csv)

## S2 risk analysis

**Can batch allocation help identify simulated datasets with extreme false-discovery proportions?** Among 300 S2 datasets, 22 (7.3%) had FDP above 0.50 for at least one of four unadjusted methods. FDP counts discoveries outside the injected set. Pre-existing expression differences can contribute to this endpoint.

Each dataset contributed one observation. Ten repeats of stratified five-fold cross-validation kept all four method evaluations together. Four inner folds selected tree complexity by Brier loss and the ridge penalty by binomial deviance using `lambda.1se`. The primary predictors were samples per group, batch total variation (TV) and full rank of the additive design. TV is half the sum of absolute differences between the groups’ batch proportions.

| Model | Mean AUROC | Average precision | Brier score ↓ |
|---|---:|---:|---:|
| Training-fold prevalence | 0.474 | 0.070 | 0.0680 |
| Depth-two probability regression tree | 0.864 | 0.255 | 0.0539 |
| Tuned ridge logistic regression | 0.945 | 0.733 | 0.0330 |
| Ridge with batch TV alone | 0.954 | 0.775 | 0.0342 |
| Oracle sensitivity using injection labels | 0.970 | 0.833 | 0.0283 |

Ridge reduced mean Brier loss by **51.5%** relative to training prevalence. TV alone ranked events slightly better. The prevalence score is constant within a fold but varies across folds, so its pooled AUROC can differ from 0.5. Repeat ranges describe split variability. All repeats reuse the same datasets.

### What the alert bands captured

| Mean held-out ridge prediction | Datasets with an event | Observed frequency | Mean prediction |
|---|---:|---:|---:|
| Below 5% | 0/205 | 0% | 3.1% |
| 5% to below 15% | 10/83 | 12.0% | 7.7% |
| At least 15% | 12/12 | 100% | 77.0% |

The 15% alert identified exactly the 12 rank-deficient designs and missed all 10 full-rank events. The 5% threshold caught all 22 events with 73 false alerts. With only 22 events, the estimated calibration intercept and slope were unstable (ridge 7.34 and 3.85, tree −0.20 and 0.85). The highest band does not establish certainty on new datasets.

The full-rank sensitivity retained ten events (AUROC 0.888, average precision 0.263). Six positive cases per inner training set triggered sparse-class warnings in `glmnet`. The oracle analysis uses unavailable truth labels. These internally cross-validated results support checking batch allocation and model rank. External validation is needed before using the bands to select methods or estimate biological error probabilities.

[Model summary](risk-analysis/results/risk/summary.csv) · [Held-out predictions](risk-analysis/results/risk/primary_heldout.csv) · [Calibration](risk-analysis/results/risk/calibration.csv) · [Alerts](risk-analysis/results/risk/alerts.csv) · [Method comparisons](risk-analysis/results/risk/method_means.csv) · [Audit log](risk-analysis/audit.log)

## Run the risk analysis in R

From the repository root, use the bundled inputs to rerun the risk models without regenerating the original differential-expression fits. Run in a working copy because the script replaces generated files under `risk-analysis/results/risk/`.

```bash
cd risk-analysis
sha256sum -c SHA256SUMS
Rscript -e 'install.packages(c("rpart","glmnet"), repos="https://cloud.r-project.org")'
Rscript scripts/07_risk_analysis.R
Rscript scripts/audit.R
cd ..
```

[Analysis code](risk-analysis/scripts/07_risk_analysis.R) · [Audit code](risk-analysis/scripts/audit.R) · [Input provenance](risk-analysis/README.md) · [R session](risk-analysis/results/risk/sessionInfo.txt) · [Figures 8–10 PDF](risk-analysis/results/risk/figures.pdf)

The recorded run used R 4.5.0, rpart 4.1.24 and glmnet 4.1-8. The install command uses current packages. A fresh run reproduced all five held-out CSVs and the rendered figure pages. PDF metadata can change on regeneration. The original 53,976 benchmark checks and Zenodo archive predate this separate risk audit.

## Figure gallery

### Figure 1. Experimental design and batch identifiability

![Experimental design and batch identifiability](figures/manuscript/Figure_01.png)

Sample allocation, design rank and residual degrees of freedom.

### Figure 2. Real-data batch adjustment

![Real-data batch adjustment](figures/manuscript/Figure_02.png)

Discovery counts, overlap and fold-change concordance. More discoveries alone cannot establish greater biological accuracy.

### Figure 3. Comparative benchmark performance

![Comparative benchmark performance](figures/manuscript/Figure_03.png)

Pooled FDR, overall power, AUROC and runtime.

### Figure 4. Simulation realism

![Simulation realism](figures/manuscript/Figure_04.png)

Library sizes, sparsity, residual dependence and injected effect sizes.

### Figure 5. Extreme false discovery events

![Extreme false discovery events](figures/manuscript/Figure_05.png)

FDP distributions, exceedance rates and cross-method concordance.

### Figure 6. Exploratory FDP associations

![Exploratory FDP associations](figures/manuscript/Figure_06.png)

Baseline expression and batch imbalance show associations with FDP. Causal effects remain unresolved.

### Figure 7. Paired effects of batch adjustment

![Paired effects of batch adjustment](figures/manuscript/Figure_07.png)

Adjusted minus unadjusted estimates for 288 eligible S2 datasets.

### Figure 8. Probability regression tree

![Probability regression tree](figures/manuscript/Figure_08.png)

Node proportions describe the 300 training datasets. They have no independent validation as probabilities. TV was the first split in 500 of 500 bootstrap fits.

### Figure 9. Observed risk by allocation

![Observed risk by allocation](figures/manuscript/Figure_09.png)

TV bands use boundaries of one-third and two-thirds. Among full-rank designs with five samples per group, 3/5 high-TV datasets had an event (95% Wilson interval 23.1–88.2%) versus 2/88 at moderate TV (0.6–7.9%).

### Figure 10. Discrimination and calibration

![Discrimination and calibration](figures/manuscript/Figure_10.png)

The curves use repeat-averaged predictions for each dataset. The performance table averages scores across repeats. The middle tree band contains one dataset.

## Supplementary figures

<details>
<summary>SF1. Scenario-specific empirical FDR</summary>

![Scenario-specific empirical FDR](figures/manuscript/SF1.png)

</details>

<details>
<summary>SF2. Conditional detection power</summary>

![Conditional detection power](figures/manuscript/SF2.png)

</details>

<details>
<summary>SF3. Overall detection power</summary>

![Overall detection power](figures/manuscript/SF3.png)

</details>

<details>
<summary>SF4. Discrimination performance</summary>

![Discrimination performance](figures/manuscript/SF4.png)

</details>

<details>
<summary>SF5. Distribution of realized FDP</summary>

![Distribution of realized FDP](figures/manuscript/SF5.png)

</details>

<details>
<summary>SF6. FDR–power trade-off</summary>

![FDR–power trade-off](figures/manuscript/SF6.png)

</details>

<details>
<summary>SF7. Loss of injected genes during filtering</summary>

![Loss of injected genes during filtering](figures/manuscript/SF7.png)

</details>

<details>
<summary>Earlier production plots and PDF files (original numbering)</summary>

#### Archive plot 1. Experimental design and batch identifiability

[![Figure 1: Experimental design and batch identifiability](figures/publication/main/Figure_01_experimental_design.png)](figures/publication/main/Figure_01_experimental_design.pdf)

*Sample allocation, design rank and residual degrees of freedom.* [PDF](figures/publication/main/Figure_01_experimental_design.pdf)

#### Archive plot 2. Real-data batch adjustment

[![Figure 2: Real-data batch adjustment](figures/publication/main/Figure_02_batch_adjustment.png)](figures/publication/main/Figure_02_batch_adjustment.pdf)

*Discovery counts, overlap and fold-change concordance; discovery counts are not biological accuracy.* [PDF](figures/publication/main/Figure_02_batch_adjustment.pdf)

#### Archive plot 3. Comparative benchmark performance

[![Figure 3: Comparative benchmark performance](figures/publication/main/Figure_03_benchmark_performance.png)](figures/publication/main/Figure_03_benchmark_performance.pdf)

*Pooled FDR, overall power, AUROC and runtime.* [PDF](figures/publication/main/Figure_03_benchmark_performance.pdf)

#### Archive plot 4. Simulation realism

[![Figure 4: Simulation realism](figures/publication/main/Figure_04_simulation_realism.png)](figures/publication/main/Figure_04_simulation_realism.pdf)

*Library sizes, sparsity, residual dependence and injected effect sizes.* [PDF](figures/publication/main/Figure_04_simulation_realism.pdf)

#### Archive plot 5. Extreme false discovery events

[![Figure 5: Extreme false discovery events](figures/publication/main/Figure_05_extreme_FDP.png)](figures/publication/main/Figure_05_extreme_FDP.pdf)

*FDP distributions, exceedance rates and cross-method concordance.* [PDF](figures/publication/main/Figure_05_extreme_FDP.pdf)

#### Archive plot 6. Exploratory FDP associations

[![Figure 6: Exploratory FDP associations](figures/publication/main/Figure_06_FDP_associations.png)](figures/publication/main/Figure_06_FDP_associations.pdf)

*Baseline expression and batch imbalance; associations are not causal.* [PDF](figures/publication/main/Figure_06_FDP_associations.pdf)

#### Archive plot 7. Pooled benchmark estimates

[![Figure 7: Pooled benchmark estimates](figures/publication/final_integration/Figure_07_original_benchmark.png)](figures/publication/final_integration/Figure_07_original_benchmark.pdf)

*Equal-scenario means and approximate 95% Monte Carlo intervals.* [PDF](figures/publication/final_integration/Figure_07_original_benchmark.pdf)

#### Archive plot 8. Paired batch-adjustment effects

[![Figure 8: Paired batch-adjustment effects](figures/publication/final_integration/Figure_08_paired_batch_effects.png)](figures/publication/final_integration/Figure_08_paired_batch_effects.pdf)

*Adjusted minus unadjusted FDR, power and AUROC.* [PDF](figures/publication/final_integration/Figure_08_paired_batch_effects.pdf)

#### Archive plot 9. Scenario-specific FDR differences

[![Figure 9: Scenario-specific FDR differences](figures/publication/final_integration/Figure_09_scenario_FDR_heatmap.png)](figures/publication/final_integration/Figure_09_scenario_FDR_heatmap.pdf)

*Positive values indicate higher empirical FDR after adjustment.* [PDF](figures/publication/final_integration/Figure_09_scenario_FDR_heatmap.pdf)

#### Archive plot 10. Paired extreme FDP events

[![Figure 10: Paired extreme FDP events](figures/publication/final_integration/Figure_10_extreme_FDP_paired.png)](figures/publication/final_integration/Figure_10_extreme_FDP_paired.pdf)

*Method-level events among 288 eligible datasets.* [PDF](figures/publication/final_integration/Figure_10_extreme_FDP_paired.pdf)

</details>

## Discussion

The benchmark illustrates a sensitivity–specificity trade-off: edgeR GLM-LRT yields the highest pooled power but also the highest empirical FDR. Limma-voom has the lowest pooled FDR but lower power. Method choice should therefore reflect the scientific objective and acceptable error rate, rather than a universal ranking.

Empirical simulations expose challenges that independent NB draws may underrepresent, including baseline expression imbalance, residual gene dependence and batch confounding. However, S1 and S2 also differ in effect-size distributions, sample-size grids and count-generation mechanisms. Their differences cannot be attributed exclusively to correlation.

Real-data batch adjustment reduces uncertainty and increases discovery counts. In contrast, the paired S2 experiment shows that adding batch covariates can increase both power and false discoveries. This is compatible with the costs of estimating nuisance parameters in small samples and the limitations of injected truth. It is not evidence that batch adjustment should generally be avoided. Experimental design, balanced allocation and appropriate covariate specification remain essential.

## Limitations

- Injected DE labels do not establish complete biological ground truth; baseline differences may remain.
- Real reference subsets reuse the calibration source, so realism comparisons are not external validation.
- AUROC uses method-specific available scores; eligible gene universes can differ.
- Monte Carlo intervals are conditional on the simulator and calibration data, and are not multiplicity-adjusted.
- Rank-deficient designs cannot separately identify batch and treatment effects.
- The audit reconstructs metrics from stored outputs; it does not independently refit every model or establish biological validity.
- Historical HPC results are retained, but original replicate-level checkpoints were unavailable locally.
- A clean-environment end-to-end rerun, final figure inspection and collaborator approval remain outstanding.

## Repository structure

```text
Final-Project-Transcriptomics/
├── README.md
├── risk-analysis/                  # R code, inputs, held-out predictions and separate audit
├── config/                         # Local R configuration
├── data/raw/                       # Reference inputs (where available)
├── data/processed/                 # Generated datasets/checkpoints (local)
├── scripts/                        # Historical and extended workflows
├── docs/provenance/                # Audit and infrastructure notes
├── figures/
│   ├── manuscript/                 # Figures 1–10 and SF1–SF7
│   ├── reviewer_validation/       # Diagnostic plots
│   └── publication/
│       ├── main/                   # Figures 1–6
│       └── final_integration/      # Earlier production plots
├── tables/
│   ├── reviewer_validation/       # Production metrics and audit tables
│   └── publication/               # Manuscript tables and manifests
└── reports/
    ├── reviewer_validation/       # Audit report
    ├── publication/               # Captions and results summaries
    └── submission/                # Archive provenance and environment
```

## Step-by-step workflow

### Step 1 — Clone and configure

```bash
git clone https://github.com/mtariqi/Final-Project-Transcriptomics.git
cd Final-Project-Transcriptomics
git switch main
```

Recorded production environment: Ubuntu 26.04, R 4.6.2, Bioconductor 3.24, Python 3.14.4. Core R packages: DESeq2 1.54.1, edgeR 5.0.0, limma 4.0.0, BiocParallel 1.48.0, statmod 1.5.2, ggplot2 4.0.5, dplyr 1.2.1, tidyr 1.3.2, patchwork 1.3.2. Python integration requires pandas, numpy and matplotlib.

Inspect [local configuration](config/local.Rprofile), [installer](scripts/00_install_local_environment.R) and [activation script](scripts/00_activate_local_environment.sh) before running. Adapt machine-specific library paths and ensure the Bottomly inputs are available. The environment inventory is not a portable dependency lockfile.

```bash
source scripts/00_activate_local_environment.sh
Rscript scripts/00_install_local_environment.R
python3 -c 'import pandas, numpy, matplotlib'
mkdir -p logs
set -o pipefail
```

### Step 2 — Historical reproduction (HPC workflow)

| Stage | Script |
|---|---|
| Load reference data | [01_load_data.R](scripts/01_load_data.R) |
| Reproduce published results | [02_reproduce_paper.R](scripts/02_reproduce_paper.R) |
| DE method definitions and testing | [03_de_methods.R](scripts/03_de_methods.R), [03b_test_methods.R](scripts/03b_test_methods.R) |
| Simulate independent and empirical counts | [04_simulate_S1.R](scripts/04_simulate_S1.R), [04b_simulate_S2.R](scripts/04b_simulate_S2.R) |
| Run benchmark | [05_run_methods.R](scripts/05_run_methods.R) |
| Real-data comparison | [06_real_data.R](scripts/06_real_data.R) |
| Evaluate results | [07_evaluate.R](scripts/07_evaluate.R) |

Historical scripts and Slurm wrappers may contain Explorer HPC-specific paths. Inspect and adapt them before execution. Do not overwrite historical outputs with local extensions. Script 16 is a historical reviewer audit utility, not the final production audit.

### Step 3 — Validate real data and calibrate simulations

Run from the repository root with the local environment activated. Inspect each script's input requirements before execution; stop if any stage fails.

```bash
Rscript scripts/17_validate_bottomly_design.R
Rscript scripts/18_batch_adjusted_DE.R
Rscript scripts/19_batch_effect_diagnostics.R
Rscript scripts/20_DESeq2_outlier_and_precision.R
Rscript scripts/21_simulation_inventory_and_validation.R
Rscript scripts/22_simulation_calibration.R
```

### Step 4 — Pilot and production simulations

```bash
Rscript scripts/23_generate_local_simulations.R pilot
Rscript scripts/24_benchmark_local_simulations.R pilot 2
Rscript scripts/23_generate_local_simulations.R production
Rscript scripts/24_benchmark_local_simulations.R production 4
```

Use fewer workers if memory is constrained. Pilot and production outputs are separate; pilot evaluations are not included in the 4,152 production count. Checkpoints support compatible reruns; do not edit fitting scripts after generating checkpoints without accounting for provenance checks.

### Step 5 — Statistical evaluation and diagnostics

```bash
Rscript scripts/25_monte_carlo_evaluation.R production
Rscript scripts/26_simulation_realism_diagnostics.R production
Rscript scripts/27_generate_publication_figures.R
```

### Step 6 — Paired batch sensitivity

```bash
Rscript scripts/27b_S2_batch_adjusted_sensitivity.R smoke 2
Rscript scripts/27b_S2_batch_adjusted_sensitivity.R production 4
```

The smoke test is optional for an already validated environment; the production analysis requires the original production datasets and metrics. Review eligibility and failure tables before proceeding.

### Step 7 — Audit and integrate

```bash
Rscript scripts/28_final_reproducibility_audit.R
python3 scripts/29_final_publication_integration.py
```

The audit requires locally generated datasets and checkpoints. A clone containing only tracked summaries is insufficient. Script 28A is a diagnostic utility for historical audit discrepancies, not a mandatory production stage. Script 29 consolidates existing results without refitting.

### Step 8 — Package and verify

Script 30 was executed on `reviewer-revision-v2` at source commit `1c84894`; it explicitly checks the branch name. Do not run it unchanged on `main`. For a new archive, review and adapt its branch/provenance guard in a new development branch, then validate the new archive independently. Preserve the existing verified archive.

```bash
# Historical packaging command, executed on the revision branch:
python3 scripts/30_final_submission_package.py
# Verify the existing archive from its containing directory:
(cd .. && sha256sum -c BINF6430_Final_Submission_1c84894.zip.sha256)
```

## Reproducibility and submission

| Recorded audit item | Result |
|---|---:|
| Production evaluations | 4,152 |
| Checkpoints audited | 1,038 |
| Reconstructed metric checks | 53,976 |
| Metric failures | 0 |
| Pooled Monte Carlo estimates audited | 44 |
| Required audit failures | 0 |
| Publication files audited by Script 28 | 44 |
| Publication checksum checks by Script 30 | 24 |
| Archive integrity | PASS |

[Final audit report](reports/reviewer_validation/FINAL_REPRODUCIBILITY_AUDIT.md) · [Audit summary](tables/reviewer_validation/final_audit/audit_summary.csv) · [Audit corrections](docs/provenance/SCRIPT_28_AUDIT_CORRECTIONS.md) · [Submission summary](reports/submission/FINAL_RESEARCH_SUMMARY.md) · [SHA-256 manifest](tables/publication/submission/submission_file_manifest.csv)

The initial audit identified numerical discrepancies arising from score-ranking and confidence-interval conventions. The audit implementation was corrected to match the production definitions, without refitting models or relaxing tolerances. The corrected audit passed.

| Archive provenance | Value |
|---|---|
| Source snapshot | `1c848947457d4d9d5b10c20fede9071284bbf6d7` |
| Merged research baseline | `368eb274c8fb7714e4227b80fdd8532b98a580e0` |
| Archive filename | `BINF6430_Final_Submission_1c84894.zip` |
| Size | 57.54 MiB |
| Manifested files | 480 (plus manifest) |
| SHA-256 | `58c22cfa0b431fbf7f084f4c0c0d7711e8a5f43a7bb3c50a35ebcb2daa2ab4ba` |

The archive is a verified local computational submission snapshot, not a downloadable GitHub release or a self-contained reproduction environment. Raw simulation data and checkpoints are not included. Subsequent README edits do not change the historical archive checksum.

[Pull request #1](https://github.com/mtariqi/Final-Project-Transcriptomics/pull/1) · [R session inventory](reports/submission/R_sessionInfo.txt) · [Python inventory](reports/submission/python_environment.txt)

## Conclusion

This study extends RNA-seq method benchmarking by combining empirical simulation, explicit uncertainty estimation, design-rank diagnostics, paired batch sensitivity and computational consistency verification. No single method provides the best performance on every metric. Batch adjustment should be justified by experimental design and interpreted through both sensitivity and false discovery behavior. Future work should use matched simulation designs, independent reference datasets, balanced batch allocation and clean-environment reproduction.

## References and citation

- Li et al. (2022). *An evaluation of RNA-seq differential analysis methods*. PLOS ONE. https://doi.org/10.1371/journal.pone.0264246
- Bottomly, D., et al. (2011). Evaluating gene expression in C57BL/6J and DBA/2J mouse striatum using RNA-Seq and microarrays. *PLOS ONE, 6*(3), e17820. https://doi.org/10.1371/journal.pone.0017820
- Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology, 15*, 550. https://doi.org/10.1186/s13059-014-0550-8
- Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: A Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics, 26*(1), 139–140. https://doi.org/10.1093/bioinformatics/btp616
- Law, C. W., Chen, Y., Shi, W., & Smyth, G. K. (2014). voom: Precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology, 15*, R29. https://doi.org/10.1186/gb-2014-15-2-r29
- Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B, 57*(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

## Citation

**Course project**  
 Eisik, M., & Islam, M. T. (2026). *Beyond independence: Reproduction and critical re-evaluation of RNA-seq differential expression methods under alternative simulation designs and batch confounding* [Course research project]. Northeastern University. https://github.com/mtariqi/Final-Project-Transcriptomics

**Archived research software**

Eisik, M., & Islam, M. T. (2026).
*Beyond independence: Reproduction and critical
re-evaluation of RNA-seq differential expression methods
under alternative simulation designs and batch confounding*
(Version 1.0.1) [Computer software]. Zenodo.

**DOI:** https://doi.org/10.5281/zenodo.25218835

Author contributions and AI-use disclosure should be confirmed by both authors in the final manuscript. No new software license is asserted here; consult repository and source-data terms before redistribution.

---
<div align="center">

**BINF-6430 · Northeastern University · Fall 2026**  
Research code, statistical evidence and transparent computational provenance.

</div>
