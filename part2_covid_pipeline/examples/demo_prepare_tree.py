#!/usr/bin/env python3
"""
Zero-dependency demo of the Part 2 "prepare tree data -> GUIDE input" step.

It fabricates a tiny synthetic single-cell table (a handful of cells, a few protein markers, a
severity label), then writes the per-tree CSV + GUIDE description (.dsc) + input.txt exactly as the
real `01_prepare_*` / `02_run_guide_trees.py` stages do — but with synthetic data and no GUIDE binary.

Run:
    python demo_prepare_tree.py
Outputs land in ./_demo_out/.
"""
from __future__ import annotations

import csv
import os
import random

OUT = os.path.join(os.path.dirname(__file__), "_demo_out")
MARKERS = ["CD4", "CD8", "CD19", "CD14"]          # stand-in protein markers
SEVERITY = ["healthy", "mild", "severe"]
N_CELLS = 80
random.seed(0)


def synth_cells(n: int) -> list[dict]:
    rows = []
    for i in range(n):
        sev = random.choice(SEVERITY)
        # severity nudges marker levels so a tree has something to split on
        bump = {"healthy": 0.0, "mild": 0.5, "severe": 1.0}[sev]
        row = {"cell_id": f"cell_{i:04d}", "patient_id": f"INCOVnnn_{i % 8:02d}"}
        for m in MARKERS:
            row[m] = round(random.gauss(bump if m == "CD14" else 0.0, 1.0), 3)
        row["Y"] = sev
        rows.append(row)
    return rows


def write_tree_csv(path: str, rows: list[dict]) -> None:
    # GUIDE reads features + label; patient_id is kept for grouping but not used as a predictor
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["cell_id", "patient_id", *MARKERS, "Y"])
        w.writeheader()
        w.writerows(rows)


def write_dsc(path: str, csv_name: str) -> None:
    roles = [("cell_id", "x"), ("patient_id", "x")] + [(m, "n") for m in MARKERS] + [("Y", "d")]
    with open(path, "w") as fh:
        fh.write(f'"{csv_name}"\nNA\n2\n')
        for idx, (name, role) in enumerate(roles, start=1):
            fh.write(f"{idx} {name} {role}\n")


def write_input(path: str) -> None:
    with open(path, "w") as fh:
        fh.write(
            'GUIDE\n 1 (model fitting)\n "output.txt"\n 1 (one tree)\n'
            ' 1 (classification)\n "tree.dsc"\n "latex.tex"\n'
            "# (illustrative subset; the real templates live in each stage's 02_run_guide_trees.py)\n"
        )


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    rows = synth_cells(N_CELLS)
    write_tree_csv(os.path.join(OUT, "tree.csv"), rows)
    write_dsc(os.path.join(OUT, "tree.dsc"), "tree.csv")
    write_input(os.path.join(OUT, "input.txt"))

    counts = {s: sum(1 for r in rows if r["Y"] == s) for s in SEVERITY}
    print("Demo prepare-tree complete. Files written to:", OUT)
    for f in sorted(os.listdir(OUT)):
        print("  -", f)
    print("\nSynthetic severity label counts:", counts)
    print("Next in the real pipeline: GUIDE reads input.txt + tree.dsc + tree.csv and fits a tree;")
    print("03_collect_latex.* then compiles latex.tex into a tree figure.")


if __name__ == "__main__":
    main()
