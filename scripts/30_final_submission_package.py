#!/usr/bin/env python3
"""
BINF-6430 Transcriptomics Final Research Project
Northeastern University
Authors: Magali Eisik and Md Tariqul Islam
December 2026

Script 30: Final submission validation and packaging.

No statistical models are refitted.
No original production results are modified.
"""

from pathlib import Path
import csv
import hashlib
import json
import platform
import subprocess
import sys
import zipfile
from datetime import datetime, timezone

ROOT = Path.cwd()

REPORT = ROOT / "reports/submission"
TABLE = ROOT / "tables/publication/submission"

REPORT.mkdir(parents=True, exist_ok=True)
TABLE.mkdir(parents=True, exist_ok=True)

def run(*args):
    return subprocess.check_output(
        args, text=True
    ).strip()

def read_csv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))

def checksum(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(
            lambda: handle.read(1024 * 1024), b""
        ):
            h.update(block)
    return h.hexdigest()

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

print("\n===== SCRIPT 30: FINAL SUBMISSION =====")

# ------------------------------------------------------------
# 1. Audit prerequisites
# ------------------------------------------------------------

audit_root = ROOT / (
    "tables/reviewer_validation/final_audit"
)

audit = {
    row["metric"]: row["value"]
    for row in read_csv(
        audit_root / "audit_summary.csv"
    )
}

expected = {
    "audit_status": "PASS",
    "simulation_datasets": "750",
    "original_evaluations": "3000",
    "adjusted_evaluations": "1152",
    "total_evaluations": "4152",
    "checkpoints_audited": "1038",
    "gene_level_metric_checks": "53976",
    "gene_level_metric_failures": "0",
    "pooled_MC_estimates_audited": "44",
    "rank_deficient_designs": "12",
    "required_failed_checks": "0",
}

for key, value in expected.items():
    require(
        audit.get(key) == value,
        f"Audit prerequisite failed: {key}"
    )

require(
    len(read_csv(audit_root / "failed_checks.csv")) == 0,
    "Failed audit checks remain."
)

print("Final reproducibility audit: PASS")

# ------------------------------------------------------------
# 2. Git provenance
# ------------------------------------------------------------

branch = run("git", "branch", "--show-current")
commit = run("git", "rev-parse", "HEAD")
remote = run("git", "remote", "get-url", "origin")

require(
    branch == "reviewer-revision-v2",
    f"Unexpected branch: {branch}"
)

# This commit identifies the analyzed input snapshot,
# not the future commit containing Script 30 outputs.

provenance = {
    "generated_utc": datetime.now(
        timezone.utc
    ).isoformat(),
    "repository": remote,
    "branch": branch,
    "source_commit": commit,
    "python_version": sys.version,
    "platform": platform.platform(),
    "audit_status": "PASS",
}

(REPORT / "submission_provenance.json").write_text(
    json.dumps(provenance, indent=2) + "\n"
)

# ------------------------------------------------------------
# 3. Validate original publication figure checksums
# ------------------------------------------------------------

checks = []

original_manifest = (
    ROOT / "tables/publication/figure_manifest.csv"
)

for row in read_csv(original_manifest):

    for kind in ("pdf", "png"):

        path = ROOT / row[kind]

        require(
            path.is_file(),
            f"Missing publication file: {path}"
        )

        observed = checksum(path, "md5")
        expected_md5 = row[f"{kind}_md5"]

        require(
            observed == expected_md5,
            f"Checksum mismatch: {path}"
        )

        checks.append({
            "path": str(path.relative_to(ROOT)),
            "expected_md5": expected_md5,
            "observed_md5": observed,
            "passed": True,
        })

print("Original publication figure checksums: PASS")

# ------------------------------------------------------------
# 4. Validate Script 29 publication files
# ------------------------------------------------------------

integration_manifest = (
    ROOT /
    "tables/publication/final_integration/"
    "publication_integration_manifest.csv"
)

for row in read_csv(integration_manifest):

    path = ROOT / row["path"]

    require(
        path.is_file(),
        f"Missing integrated output: {path}"
    )

    observed = checksum(path, "md5")

    require(
        observed == row["md5"],
        f"Integrated output checksum mismatch: {path}"
    )

    require(
        path.stat().st_size == int(row["bytes"]),
        f"File size mismatch: {path}"
    )

    checks.append({
        "path": str(path.relative_to(ROOT)),
        "expected_md5": row["md5"],
        "observed_md5": observed,
        "passed": True,
    })

with (
    TABLE / "publication_checksum_validation.csv"
).open("w", newline="") as handle:

    writer = csv.DictWriter(
        handle, fieldnames=list(checks[0])
    )
    writer.writeheader()
    writer.writerows(checks)

print("Integrated publication checksums: PASS")

# ------------------------------------------------------------
# 5. Verify main figure coverage
# ------------------------------------------------------------

main = ROOT / "figures/publication/main"
extra = ROOT / "figures/publication/final_integration"

pdfs = sorted(
    list(main.glob("Figure_*.pdf")) +
    list(extra.glob("Figure_*.pdf"))
)

pngs = sorted(
    list(main.glob("Figure_*.png")) +
    list(extra.glob("Figure_*.png"))
)

require(len(pdfs) == 10, "Expected 10 main PDFs")
require(len(pngs) == 10, "Expected 10 main PNGs")

require(
    {p.stem for p in pdfs} ==
    {p.stem for p in pngs},
    "PDF/PNG figure names differ"
)

print("Main figure coverage: 10 PDF + 10 PNG")

# ------------------------------------------------------------
# 6. Software environment inventory
# ------------------------------------------------------------

(REPORT / "python_environment.txt").write_text(
    run(sys.executable, "-m", "pip", "freeze") + "\n"
)

(REPORT / "R_sessionInfo.txt").write_text(
    run(
        "Rscript",
        "-e",
        "sessionInfo()"
    ) + "\n"
)

# ------------------------------------------------------------
# 7. Final research summary
# ------------------------------------------------------------

summary = """# Final Research Project Summary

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
"""

(REPORT / "FINAL_RESEARCH_SUMMARY.md").write_text(
    summary
)

# ------------------------------------------------------------
# 8. Collect tracked submission files
# ------------------------------------------------------------

tracked = subprocess.check_output(
    ["git", "ls-files", "-z"]
).decode().split("\0")

allowed_prefixes = (
    "scripts/",
    "config/",
    "docs/",
    "reports/",
    "tables/",
    "figures/",
    "workflow/",
)

root_files = {
    "README.md",
    "LICENSE",
    "CITATION.cff",
    "Snakefile",
    "environment.yml",
    "requirements.txt",
    "renv.lock",
    ".gitignore",
}

selected = set()

for name in tracked:

    if not name:
        continue

    if not (
        name.startswith(allowed_prefixes)
        or name in root_files
    ):
        continue

    if any(
        part in {
            "smoke", "pilot", "__pycache__",
            ".ipynb_checkpoints"
        }
        for part in Path(name).parts
    ):
        continue

    path = ROOT / name

    if path.is_file():
        selected.add(path)

selected.update(
    p for p in REPORT.iterdir() if p.is_file()
)

selected.update(
    p for p in TABLE.iterdir() if p.is_file()
)

selected.add(
    ROOT / "scripts/30_final_submission_package.py"
)

# Exclude the manifest itself from its own checksum list.
manifest_path = TABLE / "submission_file_manifest.csv"
selected.discard(manifest_path)

files = sorted(selected)

# ------------------------------------------------------------
# 9. SHA-256 submission manifest
# ------------------------------------------------------------

inventory = []

for path in files:

    inventory.append({
        "path": str(path.relative_to(ROOT)),
        "bytes": path.stat().st_size,
        "sha256": checksum(path),
    })

with manifest_path.open("w", newline="") as handle:

    writer = csv.DictWriter(
        handle, fieldnames=list(inventory[0])
    )

    writer.writeheader()
    writer.writerows(inventory)

# ------------------------------------------------------------
# 10. Create archive outside the Git repository
# ------------------------------------------------------------

archive = ROOT.parent / (
    f"BINF6430_Final_Submission_{commit[:7]}.zip"
)

with zipfile.ZipFile(
    archive,
    mode="w",
    compression=zipfile.ZIP_DEFLATED,
    compresslevel=6,
) as package:

    for path in files + [manifest_path]:

        package.write(
            path,
            arcname=str(path.relative_to(ROOT))
        )

with zipfile.ZipFile(archive) as package:

    require(
        package.testzip() is None,
        "ZIP integrity check failed"
    )

    for row in inventory:

        observed = hashlib.sha256(
            package.read(row["path"])
        ).hexdigest()

        require(
            observed == row["sha256"],
            f"Archive checksum mismatch: {row['path']}"
        )

archive_sha = checksum(archive)

archive.with_suffix(".zip.sha256").write_text(
    f"{archive_sha}  {archive.name}\n"
)

print("\n===== FINAL SUBMISSION SUMMARY =====")
print("Source commit:", commit)
print("Reproducibility audit: PASS")
print("Publication checksum checks:", len(checks))
print("Main figures: 10 PDF + 10 PNG")
print("Manifested files:", len(inventory))
print("ZIP integrity: PASS")
print("Archived file checksums: PASS")
print("Archive:", archive)
print("Archive size (MiB):",
      round(archive.stat().st_size / 1024**2, 2))
print("Archive SHA-256:", archive_sha)

print("\nSCRIPT 30 SUBMISSION PACKAGING: PASS")
