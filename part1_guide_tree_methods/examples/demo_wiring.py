#!/usr/bin/env python3
"""
Zero-dependency demo of the Part 1 wiring (no GUIDE binary, no scikit-learn required).

It fabricates a tiny synthetic train/test fold, fits a trivial probability model (real RF if
scikit-learn is importable, otherwise a deterministic stand-in), injects that probability as a
GUIDE predictor, and writes the GUIDE description (.dsc) + input.txt that the real pipeline feeds
to GUIDE. Nothing here touches real data.

Run:
    python demo_wiring.py
Outputs land in ./_demo_out/.
"""
from __future__ import annotations

import csv
import os
import random

OUT = os.path.join(os.path.dirname(__file__), "_demo_out")
FEATURES = ["MarkerA", "CD3_adt", "GeneZ"]   # one ADT marker on purpose
N_TRAIN, N_TEST = 60, 20
random.seed(42)


def make_rows(n: int) -> list[dict]:
    rows = []
    for i in range(n):
        a = round(random.gauss(0, 1), 3)
        z = round(random.gauss(0, 1), 3)
        adt = random.choice(["+", "-"])           # ADT columns are +/- in the real data
        # latent severity: depends on MarkerA and the ADT marker
        score = a + (1.0 if adt == "+" else -1.0) + 0.3 * z
        y = 1 if score > 0 else 0
        rows.append({"patient_id": f"SAMPLE_{i:03d}",
                     "MarkerA": a, "CD3_adt": adt, "GeneZ": z, "Y": y})
    return rows


def write_csv(path: str, rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["patient_id", *FEATURES, "Y"])
        w.writeheader()
        w.writerows(rows)


def adt_to_num(v):
    return 1 if v == "+" else 0


def rf_probabilities(train: list[dict], test: list[dict]) -> list[float]:
    """Real RandomForest if sklearn is available; else a deterministic logistic stand-in."""
    X_tr = [[r["MarkerA"], adt_to_num(r["CD3_adt"]), r["GeneZ"]] for r in train]
    y_tr = [r["Y"] for r in train]
    X_te = [[r["MarkerA"], adt_to_num(r["CD3_adt"]), r["GeneZ"]] for r in test]
    try:
        from sklearn.ensemble import RandomForestClassifier
        clf = RandomForestClassifier(n_estimators=100, random_state=42)
        clf.fit(X_tr, y_tr)
        return [float(p[1]) for p in clf.predict_proba(X_te)]
    except Exception:
        import math
        return [round(1 / (1 + math.exp(-(x[0] + (1 if x[1] else -1)))), 3) for x in X_te]


def write_dsc(path: str, csv_name: str) -> None:
    """Minimal GUIDE description file: column name, missing code, role (d=dependent, n=numeric)."""
    cols = [("patient_id", "x"), ("MarkerA", "n"), ("CD3_adt", "c"),
            ("GeneZ", "n"), ("rf_prob", "n"), ("Y", "d")]
    with open(path, "w") as fh:
        fh.write(f'"{csv_name}"\nNA\n2\n')
        for idx, (name, role) in enumerate(cols, start=1):
            fh.write(f"{idx} {name} {role}\n")


def write_input(path: str) -> None:
    """A trimmed GUIDE input.txt for a logistic-regression tree (option 7)."""
    with open(path, "w") as fh:
        fh.write(
            'GUIDE\n 1 (model fitting)\n "output.txt"\n 1 (one tree)\n 2 (regression)\n'
            ' 7 (logistic)\n "train.dsc"\n "latex.tex"\n'
            "# (illustrative subset; the real template is in cv_comparison/guide2/run_guide2.py)\n"
        )


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    train, test = make_rows(N_TRAIN), make_rows(N_TEST)

    write_csv(os.path.join(OUT, "test.csv"), test)

    # inject the RF probability into the TRAIN table (mirrors add_rf_prob_to_guide2.py)
    probs = rf_probabilities(train, test)
    for r in train:
        r["rf_prob"] = round(random.random(), 3)        # placeholder for train-fold probs
    train_path = os.path.join(OUT, "train.csv")
    with open(train_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["patient_id", *FEATURES, "rf_prob", "Y"])
        w.writeheader()
        w.writerows(train)

    write_dsc(os.path.join(OUT, "train.dsc"), "train.csv")
    write_input(os.path.join(OUT, "input.txt"))

    print("Demo wiring complete. Files written to:", OUT)
    for f in sorted(os.listdir(OUT)):
        print("  -", f)
    print(f"\nRF test-fold probabilities (first 5): {probs[:5]}")
    print("Next in the real pipeline: GUIDE reads input.txt + train.dsc + train.csv,")
    print("fits a logistic tree, emits pred.R, which is then applied to test.csv.")


if __name__ == "__main__":
    main()
