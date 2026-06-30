#!/usr/bin/env python3
"""
Write .dsc files matching the format of existing G*.dsc, based on CSV headers.

Intended for RF outputs arranged as:
  py_random_forest_prediction/<cell_type>/<group>/*_with_rf_predictions.csv

Role rules:
- Y -> d
- columns ending with _adt -> c
- full_clustering -> c
- rf_pred_class -> c
- Sex, Age_interval -> f
- prob_* -> e
- everything else -> s  (including prob_* columns)

Usage:
  /path/to/conda/envs/part1_rf/bin/python write_dsc_files.py \\
    --input-root /path/to/py_random_forest_prediction --overwrite
"""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path
from typing import List


def read_header(csv_path: Path) -> List[str]:
    # Read only the first row (header) safely for huge files
    with csv_path.open(newline="") as f:
        r = csv.reader(f)
        return next(r)


def infer_role(col: str) -> str:
    if col == "Y":
        return "d"
    if col.endswith("_adt"):
        return "c"
    if col in {"full_clustering", "rf_pred_class"}:
        return "c"
    if col in {"Sex", "Age_interval"}:
        return "f"
    if col.startswith("prob_"):
        return "e"
    return "s"


def write_dsc(csv_path: Path, dsc_path: Path) -> None:
    cols = read_header(csv_path)
    lines = []
    lines.append(f"\"{csv_path.name}\"")
    lines.append("NA")
    lines.append("2")
    for i, col in enumerate(cols, start=1):
        role = infer_role(col)
        lines.append(f'{i} "{col}" "{role}"')
    dsc_path.write_text("\n".join(lines) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-root", type=Path, required=True)
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    root: Path = args.input_root.resolve()
    if not root.exists():
        raise SystemExit(f"input-root does not exist: {root}")

    csv_files = sorted(root.rglob("*_with_rf_predictions.csv"))
    if not csv_files:
        raise SystemExit(f"No *_with_rf_predictions.csv found under: {root}")

    written = 0
    skipped = 0
    failed = 0

    for csv_path in csv_files:
        group_dir = csv_path.parent
        group = group_dir.name  # expects G1/G2/...
        dsc_path = group_dir / f"{group}.dsc"

        if dsc_path.exists() and not args.overwrite:
            skipped += 1
            continue

        try:
            write_dsc(csv_path, dsc_path)
            written += 1
        except Exception as e:
            failed += 1
            print(f"ERROR writing {dsc_path}: {e}")

    print("Done.")
    print("  Written:", written)
    print("  Skipped:", skipped)
    print("  Failed:", failed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


