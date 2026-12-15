#!/usr/bin/env python3
"""
BINF-6430 Transcriptomics — Final Group Project
Authors: Magali Eisik and Md Tariqul Islam
Northeastern University | December 2026

Script 29: Publication integration using audited outputs.
No statistical models are refitted.
"""

from pathlib import Path
import hashlib
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(".")
TABLES = ROOT / "tables/publication/final_integration"
FIGURES = ROOT / "figures/publication/final_integration"
REPORTS = ROOT / "reports/publication"

for directory in (TABLES, FIGURES, REPORTS):
    directory.mkdir(parents=True, exist_ok=True)

AUDIT = ROOT / "tables/reviewer_validation/final_audit"
S2 = ROOT / "tables/reviewer_validation/S2_batch_sensitivity/production"
ORIG = ROOT / "tables/reviewer_validation/monte_carlo/production"

METHODS = [
    "DESeq2",
    "edgeR_GLM_LRT",
    "edgeR_QL",
    "limma_voom",
]
LABELS = {
    "DESeq2": "DESeq2",
    "edgeR_GLM_LRT": "edgeR GLM-LRT",
    "edgeR_QL": "edgeR QL",
    "limma_voom": "limma-voom",
}
COLORS = {
    "DESeq2": "#AA3377",
    "edgeR_GLM_LRT": "#CC6677",
    "edgeR_QL": "#4477AA",
    "limma_voom": "#228833",
}

def load(path):
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path)

audit = load(AUDIT / "audit_summary.csv")
av = dict(zip(audit["metric"], audit["value"].astype(str)))

expected = {
    "audit_status": "PASS",
    "simulation_datasets": "750",
    "original_evaluations": "3000",
    "adjusted_evaluations": "1152",
    "gene_level_metric_failures": "0",
    "required_failed_checks": "0",
}
for key, value in expected.items():
    if av.get(key) != value:
        raise RuntimeError(f"Audit prerequisite failed: {key}")

original = load(ORIG / "pooled_stratified_performance.csv")
paired = load(S2 / "pooled_equal_scenario_paired_differences.csv")
scenario = load(S2 / "scenario_paired_differences_MCSE.csv")
events = load(S2 / "extreme_FDP_paired_events.csv")
eligibility = load(S2 / "S2_design_eligibility_summary.csv")
design = load(S2 / "S2_design_audit.csv")
paired_replicates = load(S2 / "paired_adjusted_unadjusted_metrics.csv")
warnings = load(AUDIT / "warning_summary.csv")

assert len(paired) == 16
assert len(scenario) == 96
assert len(paired_replicates) == 1152
assert set(paired["method"]) == set(METHODS)
assert int(eligibility.loc[
    eligibility["eligibility"] == "rank_deficient",
    "datasets"
].sum()) == 12
assert len(warnings) == 2
assert warnings["failed"].eq(0).all()
assert warnings["evaluations_with_warnings"].eq(0).all()

# ------------------------------------------------------------
# Table 1: Original benchmark
# ------------------------------------------------------------

metrics = ["FDP", "TPR_overall", "AUROC"]
rows = []
for method in METHODS:
    for metric in metrics:
        x = original[
            (original["method"] == method) &
            (original["metric"] == metric)
        ]
        assert len(x) == 1
        a = x.iloc[0]
        rows.append({
            "method": method,
            "metric": metric,
            "scenarios": int(a["scenarios"]),
            "replicates": int(a["available_replicates"]),
            "mean": a["mean"],
            "mcse": a["stratified_mcse"],
            "ci_lower": a["ci_lower"],
            "ci_upper": a["ci_upper"],
        })

table1 = pd.DataFrame(rows)
table1.to_csv(
    TABLES / "Table_01_original_benchmark.csv", index=False
)

# ------------------------------------------------------------
# Table 2: Paired batch sensitivity
# ------------------------------------------------------------

table2 = paired.copy()
table2["difference_percentage_points"] = np.where(
    table2["metric"].isin(
        ["delta_FDP", "delta_TPR_overall", "delta_TPR_conditional"]
    ),
    100 * table2["mean_difference"],
    np.nan,
)
table2["ci_excludes_zero"] = (
    (table2["ci_lower"] > 0) |
    (table2["ci_upper"] < 0)
)
table2.to_csv(
    TABLES / "Table_02_paired_batch_sensitivity.csv",
    index=False,
)

# ------------------------------------------------------------
# Table 3: Eligibility, extreme FDP and audit
# ------------------------------------------------------------

eligibility.to_csv(
    TABLES / "Table_03_design_eligibility.csv",
    index=False,
)

threshold_events = events[
    np.isclose(events["threshold"], 0.5)
].copy()
threshold_events.to_csv(
    TABLES / "Table_04_extreme_FDP_events.csv",
    index=False,
)

# ------------------------------------------------------------
# Figure 1: Original benchmark FDR and overall power
# ------------------------------------------------------------

fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
for ax, metric, title in zip(
    axes,
    ["FDP", "TPR_overall"],
    ["Empirical FDR", "Overall detection power"],
):
    sub = table1[table1["metric"] == metric]
    for i, method in enumerate(METHODS):
        a = sub[sub["method"] == method].iloc[0]
        ax.errorbar(
            a["mean"] * 100,
            i,
            xerr=np.array([[
                (a["mean"] - a["ci_lower"]) * 100
            ], [
                (a["ci_upper"] - a["mean"]) * 100
            ]]),
            fmt="o",
            color=COLORS[method],
            capsize=4,
        )
    ax.set_yticks(range(len(METHODS)), [
        LABELS[m] for m in METHODS
    ])
    ax.invert_yaxis()
    ax.set_xlabel("Percentage (%)")
    ax.set_title(title)
    ax.grid(axis="x", alpha=0.2)
    if metric == "FDP":
        ax.axvline(5, color="gray", ls="--", lw=1)
fig.suptitle("Original benchmark: equal weighting of 15 scenarios")
fig.tight_layout()
fig.savefig(FIGURES / "Figure_07_original_benchmark.pdf")
fig.savefig(
    FIGURES / "Figure_07_original_benchmark.png", dpi=300
)
plt.close(fig)

# ------------------------------------------------------------
# Figure 2: Paired effects with 95% Monte Carlo intervals
# ------------------------------------------------------------

fig, axes = plt.subplots(1, 3, figsize=(15, 5.5))
plot_metrics = [
    ("delta_FDP", "Empirical FDR", 100, "Percentage points"),
    ("delta_TPR_overall", "Overall power", 100, "Percentage points"),
    ("delta_AUROC", "AUROC", 1, "AUROC difference"),
]

for ax, (metric, title, scale, unit) in zip(
    axes, plot_metrics
):
    sub = paired[paired["metric"] == metric]
    for i, method in enumerate(METHODS):
        a = sub[sub["method"] == method].iloc[0]
        mu = a["mean_difference"] * scale
        lo = a["ci_lower"] * scale
        hi = a["ci_upper"] * scale
        ax.errorbar(
            mu, i,
            xerr=np.array([[mu - lo], [hi - mu]]),
            fmt="o",
            color=COLORS[method],
            capsize=4,
        )
    ax.axvline(0, color="gray", ls="--", lw=1)
    ax.set_yticks(range(len(METHODS)), [
        LABELS[m] for m in METHODS
    ])
    ax.invert_yaxis()
    ax.set_title(title)
    ax.set_xlabel(unit)
    ax.grid(axis="x", alpha=0.2)

fig.suptitle(
    "Batch adjusted minus unadjusted: "
    "equal weighting of six eligible scenarios"
)
fig.tight_layout()
fig.savefig(FIGURES / "Figure_08_paired_batch_effects.pdf")
fig.savefig(
    FIGURES / "Figure_08_paired_batch_effects.png", dpi=300
)
plt.close(fig)

# ------------------------------------------------------------
# Figure 3: Scenario-by-method FDP differences
# ------------------------------------------------------------

sub = scenario[scenario["metric"] == "delta_FDP"].copy()
mat = np.zeros((6, 4))
scenario_order = [
    (3, 0.05), (3, 0.1), (3, 0.25),
    (5, 0.05), (5, 0.1), (5, 0.25),
]

for i, (n, de) in enumerate(scenario_order):
    for j, method in enumerate(METHODS):
        x = sub[
            (sub["n"] == n) &
            np.isclose(sub["prop_de"], de) &
            (sub["method"] == method)
        ]
        assert len(x) == 1
        mat[i, j] = 100 * x.iloc[0]["mean"]

fig, ax = plt.subplots(figsize=(9, 5.7))
lim = max(abs(mat.min()), abs(mat.max()))
image = ax.imshow(mat, cmap="RdBu_r", vmin=-lim, vmax=lim)
ax.set_xticks(range(4), [LABELS[m] for m in METHODS])
ax.set_yticks(range(6), [
    f"n={n}, DE={de:.0%}" for n, de in scenario_order
])
for i in range(6):
    for j in range(4):
        ax.text(
            j, i, f"{mat[i,j]:+.2f}",
            ha="center", va="center", fontsize=10,
            color="black" if abs(mat[i,j]) < lim*0.65 else "white",
        )
fig.colorbar(
    image, ax=ax,
    label="Change in empirical FDR (percentage points)"
)
ax.set_title("Scenario-specific paired FDR differences")
fig.tight_layout()
fig.savefig(FIGURES / "Figure_09_scenario_FDR_heatmap.pdf")
fig.savefig(
    FIGURES / "Figure_09_scenario_FDR_heatmap.png", dpi=300
)
plt.close(fig)

# ------------------------------------------------------------
# Figure 4: Extreme FDP method-level events
# ------------------------------------------------------------

event_counts = threshold_events.groupby(
    "method", as_index=False
)[["before_events", "after_events"]].sum()

event_counts = event_counts.set_index("method").loc[METHODS]

x = np.arange(len(METHODS))
fig, ax = plt.subplots(figsize=(9, 5.5))
ax.bar(
    x - 0.2,
    event_counts["before_events"],
    width=0.4, label="Unadjusted", color="#858585"
)
ax.bar(
    x + 0.2,
    event_counts["after_events"],
    width=0.4, label="Batch adjusted", color="#4477AA"
)
ax.set_xticks(x, [LABELS[m] for m in METHODS])
ax.set_ylabel("Method-level evaluations with FDP > 50%")
ax.set_title("Extreme FDP among 288 paired-eligible datasets")
ax.legend(frameon=False)
ax.grid(axis="y", alpha=0.2)
fig.tight_layout()
fig.savefig(FIGURES / "Figure_10_extreme_FDP_paired.pdf")
fig.savefig(
    FIGURES / "Figure_10_extreme_FDP_paired.png", dpi=300
)
plt.close(fig)

# ------------------------------------------------------------
# Integrity checks and publication manifest
# ------------------------------------------------------------

assert int(event_counts["before_events"].sum()) == 31
assert int(event_counts["after_events"].sum()) == 17
assert len(list(FIGURES.glob("*.pdf"))) == 4
assert len(list(FIGURES.glob("*.png"))) == 4

files = sorted(
    list(TABLES.glob("*.csv")) +
    list(FIGURES.glob("*.pdf")) +
    list(FIGURES.glob("*.png"))
)

manifest_rows = []
for path in files:
    digest = hashlib.md5(path.read_bytes()).hexdigest()
    manifest_rows.append({
        "path": str(path),
        "bytes": path.stat().st_size,
        "md5": digest,
    })

pd.DataFrame(manifest_rows).to_csv(
    TABLES / "publication_integration_manifest.csv",
    index=False,
)

summary = {
    "audit_status": "PASS",
    "original_datasets": 750,
    "original_evaluations": 3000,
    "adjusted_evaluations": 1152,
    "total_evaluations": 4152,
    "paired_S2_eligible_datasets": 288,
    "S2_rank_deficient": 12,
    "method_level_extreme_before": 31,
    "method_level_extreme_after": 17,
    "primary_pooled_weighting": "equal_scenario",
    "limitations": [
        "Injected truth may not represent all baseline biology.",
        "Monte Carlo intervals are conditional on simulation design.",
        "Reported intervals are nominal, not multiplicity-adjusted.",
        "No new model fitting was performed.",
    ],
}
(REPORTS / "final_integration_summary.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

captions = """# Additional Publication Figure Captions

## Figure 7. Original RNA-seq benchmark performance
Equal-scenario-weighted empirical FDR and overall detection
power across 15 simulation scenarios, with approximate 95%
Monte Carlo confidence intervals. The dashed line in the
FDR panel represents the nominal 5% threshold.

## Figure 8. Batch-adjustment paired sensitivity estimates
Equal-scenario-weighted paired differences in empirical FDR,
overall power, and AUROC across six S2 scenarios. Intervals
represent approximate 95% Monte Carlo confidence intervals.
Changes are adjusted minus unadjusted.

## Figure 9. Scenario-specific effects of batch adjustment
Heatmap of paired empirical FDR differences by sample size,
injected DE proportion, and statistical method. Positive
values represent increased average FDP after adjustment.

## Figure 10. Extreme FDP method-level events
Number of method-level evaluations exceeding 50% FDP before
and after batch adjustment among the 288 eligible empirical
datasets. These counts are not independent dataset counts.

All results are conditional on injected differential
expression truth. Scenario-level effects are exploratory.
"""
(REPORTS / "final_integration_captions.md").write_text(captions)

print("\n===== SCRIPT 29 COMPLETED =====")
print("Final audit prerequisite: PASS")
print("Publication tables: 4")
print("Publication figures: 4 PDF + 4 PNG")
print("Original six figures: unchanged")
print("All outputs: created successfully")
