#!/usr/bin/env python3
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 00_add_script_headers.py
# === BINF-6430 ACADEMIC HEADER END ===

"""Standardize academic headers across project-owned scripts."""

import argparse
import re
import shutil
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent

EXTENSIONS = {
    ".r",
    ".py",
    ".sh",
    ".bash",
    ".sbatch",
    ".slurm",
    ".rprofile",
}

EXCLUDED = {
    ".git",
    "external",
    "vendor",
    "renv",
    ".venv",
    "venv",
    "__pycache__",
    "backups",
    "node_modules",
}

BEGIN = "# === BINF-6430 ACADEMIC HEADER BEGIN ==="
END = "# === BINF-6430 ACADEMIC HEADER END ==="


def make_header(filename):
    return "\n".join([
        BEGIN,
        "# Project     : RNA-seq Differential Expression Methods Benchmark",
        "# Course      : BINF-6430 - Transcriptomics",
        "# Authors     : Magali Eisik and Md Tariqul Islam",
        "# University  : Northeastern University",
        "# Department  : Bioinformatics Department",
        "# Date        : Dec 13, 2026",
        "# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics",
        f"# Script      : {filename}",
        END,
        "",
    ])


def remove_generated_header(text):

    pattern = (
        r"(?ms)^"
        + re.escape(BEGIN)
        + r"\r?\n.*?^"
        + re.escape(END)
        + r"(?:\r?\n|$)"
    )

    return re.sub(pattern, "", text)


def update_content(text, filename):

    text = remove_generated_header(text)

    lines = text.splitlines(keepends=True)

    index = 0

    # Preserve executable shebang.
    if lines and lines[0].startswith("#!"):
        index = 1

    # Preserve Python encoding declaration.
    if Path(filename).suffix.lower() == ".py":
        for i, line in enumerate(lines[:2]):
            if re.match(
                r"^[ \t\f]*#.*?coding[:=]\s*[-\w.]+",
                line
            ):
                index = max(index, i + 1)

    # Header comments do not interfere with Slurm directives.
    # Preserve all existing directives and executable statements.

    prefix = "".join(lines[:index])
    body = "".join(lines[index:])

    if prefix and not prefix.endswith("\n"):
        prefix += "\n"

    return prefix + make_header(filename) + body


def discover_scripts():

    found = []

    for folder in ("scripts", "config", "workflow"):

        directory = ROOT / folder

        if not directory.exists():
            continue

        for path in directory.rglob("*"):

            if not path.is_file() or path.is_symlink():
                continue

            relative = path.relative_to(ROOT)

            if any(part in EXCLUDED for part in relative.parts):
                continue

            if (
                path.suffix.lower() in EXTENSIONS
                or path.name == ".Rprofile"
                or path.name == "Snakefile"
            ):
                found.append(path)

    return sorted(set(found))


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--apply",
        action="store_true",
        help="Apply changes instead of dry run."
    )

    args = parser.parse_args()

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")

    backup_root = (
        ROOT / "backups" / f"script_headers_{timestamp}"
    )

    files = discover_scripts()

    changed = 0
    unchanged = 0
    failed = 0

    print("=" * 78)
    print("BINF-6430 ACADEMIC HEADER MANAGEMENT")
    print("=" * 78)

    print("Mode:", "APPLY" if args.apply else "DRY RUN")
    print("Authors: Magali Eisik and Md Tariqul Islam")
    print("Scripts discovered:", len(files))
    print()

    for path in files:

        relative = path.relative_to(ROOT)

        try:

            original = path.read_bytes().decode("utf-8")

            modified = update_content(
                original,
                path.name
            )

            # Preserve CRLF line endings if originally used.
            if "\r\n" in original:
                modified = (
                    modified.replace("\r\n", "\n")
                    .replace("\n", "\r\n")
                )

            if original == modified:

                print(f"[UNCHANGED] {relative}")
                unchanged += 1
                continue

            if args.apply:

                backup = backup_root / relative

                backup.parent.mkdir(
                    parents=True,
                    exist_ok=True
                )

                shutil.copy2(path, backup)

                path.write_bytes(modified.encode("utf-8"))

                print(f"[UPDATED] {relative}")

            else:

                print(f"[WOULD UPDATE] {relative}")

            changed += 1

        except Exception as exc:

            print(f"[FAILED] {relative}: {exc}")
            failed += 1

    print()
    print("=" * 78)
    print("SUMMARY")
    print("=" * 78)

    print("Scripts discovered:", len(files))
    print("Scripts changed:", changed)
    print("Scripts unchanged:", unchanged)
    print("Scripts failed:", failed)

    if args.apply and changed:
        print("Backups:", backup_root)

    if not args.apply:
        print("Dry run complete. No files modified.")

    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

