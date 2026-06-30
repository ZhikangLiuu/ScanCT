#!/usr/bin/env python3
"""
Combine the cross-validated metrics of GUIDE 2 and Random Forest into one long table (and a boxplot).

Reads the shipped per-method CV metric CSVs in results/ and writes:
  - results/cv_comparison.csv          (Method, CellType, Group, AUC, F1, Precision, Recall)
  - results/cv_comparison_boxplot.png  (AUC/F1/Precision/Recall by method; only if matplotlib present)

Methods (both cross-validated, out-of-sample), over G1-G3 x 5 cell types:
  - GUIDE 2        : GUIDE logistic tree + RF probability as a predictor  -> guide2_cv_metrics.csv
  - Random Forest  : RandomForestClassifier(n_estimators=100), seed 42    -> rf_cv_metrics.csv

Pure stdlib (no pandas); the boxplot step is skipped gracefully if matplotlib is absent.
"""

import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
GROUPS = ("G1", "G2", "G3")

SOURCES = {
    "GUIDE 2": ("guide2_cv_metrics.csv",
                {"AUC": "AUC", "F1": "F1", "Precision": "Precision", "Recall": "Recall"}),
    "Random Forest": ("rf_cv_metrics.csv",
                      {"AUC": "AUC", "F1": "F1", "Precision": "Precision", "Recall": "Recall"}),
}


def _read(path, colmap):
    out = {}
    with open(os.path.join(RES, path)) as f:
        for r in csv.DictReader(f):
            if r["Group"] not in GROUPS:
                continue
            out[(r["CellType"], r["Group"])] = {std: float(r[src]) for std, src in colmap.items()}
    return out


def build_long():
    rows = []
    for method, (path, colmap) in SOURCES.items():
        for (ct, g), m in sorted(_read(path, colmap).items()):
            rows.append({"Method": method, "CellType": ct, "Group": g,
                         "AUC": round(m["AUC"], 4), "F1": round(m["F1"], 4),
                         "Precision": round(m["Precision"], 4), "Recall": round(m["Recall"], 4)})
    return rows


def main():
    rows = build_long()
    out_csv = os.path.join(RES, "cv_comparison.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["Method", "CellType", "Group", "AUC", "F1", "Precision", "Recall"])
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {out_csv} ({len(rows)} rows)")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available; skipping boxplot (run in an env with matplotlib to produce it).")
        return

    methods = list(SOURCES)
    metrics = ["AUC", "F1", "Precision", "Recall"]
    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    for ax, metric in zip(axes.flat, metrics):
        ax.boxplot([[r[metric] for r in rows if r["Method"] == m] for m in methods],
                   labels=methods, patch_artist=True)
        ax.set_title(f"{metric} (5-fold CV, G1-G3 x 5 cell types)")
        ax.set_ylim(0, 1)
    fig.tight_layout()
    out_png = os.path.join(RES, "cv_comparison_boxplot.png")
    fig.savefig(out_png, dpi=150)
    print(f"Wrote {out_png}")


if __name__ == "__main__":
    main()
