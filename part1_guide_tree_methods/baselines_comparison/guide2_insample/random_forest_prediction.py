#!/usr/bin/env python3
"""
Random forest prediction on 87sub5000 CSVs (mirrors GUIDEII/random_forest_prediction.R).

What it does (per cell_type/group CSV):
- reads CSV
- finds response column (prefers "Y"; otherwise tries to infer a binary column)
- drops rows with NA
- all data is used for training with random_state=123
- trains RandomForestClassifier with n_estimators=100
- predicts class + probabilities for the FULL dataset (like the R script)
- writes:
  - <group>_with_rf_predictions.csv
  - <group>_rf_importance.csv
Also writes a summary CSV with accuracy/AUC per file.

Run (using your conda env):
  /path/to/conda/envs/part1_rf/bin/python 26.1.7_rerun_naive1_GUIDEII/GUIDEII/random_forest_prediction.py
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier


CELL_TYPES_DEFAULT = ["B", "CD4T", "CD8T", "T", "Mononuclear"]


def _infer_y_col(df: pd.DataFrame) -> str:
    if "Y" in df.columns:
        return "Y"

    # Mirror the R script: look for numeric columns with only 0/1 values
    binary_cols: List[str] = []
    for col in df.columns:
        s = df[col]
        if pd.api.types.is_numeric_dtype(s):
            vals = set(pd.unique(s.dropna()))
            if vals and vals.issubset({0, 1}):
                binary_cols.append(col)

    if len(binary_cols) == 1:
        return binary_cols[0]

    # If the first column is binary, use it
    if len(df.columns) > 0:
        first = df.columns[0]
        s = df[first]
        if pd.api.types.is_numeric_dtype(s):
            vals = set(pd.unique(s.dropna()))
            if vals and vals.issubset({0, 1}):
                return first

    raise ValueError("Cannot identify response variable Y. Please specify the column name.")


def _prepare_xy(df: pd.DataFrame, y_col: str) -> Tuple[pd.DataFrame, pd.Series]:
    df = df.copy()

    # Convert Y to categorical labels (like R factor)
    y = df[y_col]
    if pd.api.types.is_numeric_dtype(y):
        y = y.astype("Int64").astype(str)
    else:
        y = y.astype(str)

    X = df.drop(columns=[y_col])

    # Coerce numeric-looking object columns to numbers; keep others as categorical
    for col in X.columns:
        if X[col].dtype == "object":
            coerced = pd.to_numeric(X[col], errors="coerce")
            # If coercion retains most values, use numeric; else keep as string category
            if coerced.notna().mean() > 0.95:
                X[col] = coerced
            else:
                X[col] = X[col].astype(str)

    # One-hot encode remaining non-numeric columns
    non_numeric = [c for c in X.columns if not pd.api.types.is_numeric_dtype(X[c])]
    if non_numeric:
        X = pd.get_dummies(X, columns=non_numeric, dummy_na=False)

    # Make sure all predictors are finite numbers
    X = X.replace([np.inf, -np.inf], np.nan)
    return X, y


def _read_csv(path: Path, max_rows: Optional[int] = None) -> pd.DataFrame:
    # dtype_backend isn't available in pandas 1.5.3; keep it simple
    return pd.read_csv(path, nrows=max_rows)


def process_one_csv(
    csv_path: Path,
    output_dir: Path,
    n_estimators: int,
    seed: int,
    positive_class: Optional[str] = None,
    max_rows: Optional[int] = None,
) -> Dict[str, object]:
    df = _read_csv(csv_path, max_rows=max_rows)
    y_col = _infer_y_col(df)

    # Drop NA rows (like tidyr::drop_na())
    df = df.dropna()

    X, y = _prepare_xy(df, y_col=y_col)

    # Train on ALL data (this is the model used for the exported probabilities)
    clf = RandomForestClassifier(
        n_estimators=n_estimators,
        random_state=seed,
        n_jobs=-1,
        class_weight=None,
        oob_score=False,
    )
    clf.fit(X, y)

    # Predictions on FULL dataset (like R script)
    pred_class = clf.predict(X)
    prob = clf.predict_proba(X)
    classes = [str(c) for c in clf.classes_]
    class_to_idx = {cls: i for i, cls in enumerate(classes)}

    out_df = df.copy()
    out_df["rf_pred_class"] = pred_class
    for i, cls in enumerate(classes):
        out_df[f"prob_{cls}"] = prob[:, i]

    # Convenience column: explicitly represent P(Y == positive_class | X)
    # If not specified, default to "1" when present; otherwise (binary) use the 2nd class.
    pos = None
    if positive_class is not None:
        pos = str(positive_class)
    elif "1" in class_to_idx:
        pos = "1"
    elif len(classes) == 2:
        pos = classes[1]
    if pos is not None and pos in class_to_idx:
        out_df["prob_Y1"] = prob[:, class_to_idx[pos]]

    # Feature importance (Gini importance analog)
    imp = pd.DataFrame(
        {
            "Variable": X.columns,
            "MeanDecreaseGini": clf.feature_importances_.astype(float),
        }
    ).sort_values("MeanDecreaseGini", ascending=False)

    output_dir.mkdir(parents=True, exist_ok=True)
    out_pred_csv = output_dir / f"{csv_path.stem}_with_rf_predictions.csv"
    out_imp_csv = output_dir / f"{csv_path.stem}_rf_importance.csv"

    out_df.to_csv(out_pred_csv, index=False)
    imp.to_csv(out_imp_csv, index=False)

    return {
        "csv": str(csv_path),
        "y_col": y_col,
        "n_rows": int(df.shape[0]),
        "n_features": int(X.shape[1]),
        "positive_class": pos,
        "predictions_csv": str(out_pred_csv),
        "importance_csv": str(out_imp_csv),
    }


def find_csvs(input_root: Path, cell_types: List[str], groups: List[str]) -> List[Tuple[str, str, Path]]:
    found: List[Tuple[str, str, Path]] = []
    for cell_type in cell_types:
        for group in groups:
            group_dir = input_root / cell_type / group
            if not group_dir.exists():
                continue
            # Prefer files that look like the main dataset, not the cart output
            # e.g., "G2heal0_asy+mil1.csv" etc.
            candidates = sorted([p for p in group_dir.glob(f"{group}*heal*.csv") if p.is_file()])
            if not candidates:
                # fallback: any CSV in that directory (but avoid nested cart outputs)
                candidates = sorted([p for p in group_dir.glob("*.csv") if p.is_file()])
            if candidates:
                found.append((cell_type, group, candidates[0]))
    return found


def main() -> int:
    script_dir = Path(__file__).resolve().parent
    default_input_root = (script_dir.parent / "87sub5000").resolve()
    default_output_root = (script_dir / "py_random_forest_prediction").resolve()

    ap = argparse.ArgumentParser()
    ap.add_argument("--input-root", type=Path, default=default_input_root, help="Path to 87sub5000 folder")
    ap.add_argument("--output-root", type=Path, default=default_output_root, help="Where to write outputs")
    ap.add_argument("--cell-types", nargs="*", default=CELL_TYPES_DEFAULT)
    ap.add_argument("--groups", nargs="*", default=["G1", "G2", "G3", "G4"])
    ap.add_argument("--n-estimators", type=int, default=100, help="Number of trees")
    ap.add_argument("--seed", type=int, default=123)
    ap.add_argument(
        "--positive-class",
        default=None,
        help='For binary Y, which class label is treated as "Y=1" (default: "1" if present).',
    )
    ap.add_argument("--max-rows", type=int, default=None, help="Debug: only read first N rows from each CSV")
    ap.add_argument("--dry-run", action="store_true", help="List matched CSVs and exit")
    args = ap.parse_args()

    input_root: Path = args.input_root
    output_root: Path = args.output_root

    matched = find_csvs(input_root, args.cell_types, args.groups)
    if args.dry_run:
        print("Matched CSVs:")
        for cell_type, group, p in matched:
            print(f"  {cell_type}\t{group}\t{p}")
        return 0

    if not matched:
        raise SystemExit(f"No CSVs found under input-root: {input_root}")

    results: List[Dict[str, object]] = []
    for cell_type, group, csv_path in matched:
        print(f"Processing {cell_type} {group}: {csv_path.name}")
        # Write into a structured folder: <output_root>/<cell_type>/<group>/
        out_dir = output_root / cell_type / group
        res = process_one_csv(
            csv_path=csv_path,
            output_dir=out_dir,
            n_estimators=args.n_estimators,
            seed=args.seed,
            positive_class=args.positive_class,
            max_rows=args.max_rows,
        )
        res["CellType"] = cell_type
        res["Group"] = group
        results.append(res)

    summary = pd.DataFrame(results)
    summary_csv = output_root / "rf_model_summary.csv"
    output_root.mkdir(parents=True, exist_ok=True)
    summary.to_csv(summary_csv, index=False)
    print(f"Done. Summary saved to {summary_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


# /path/to/conda/envs/part1_rf/bin/python /path/to/project/GUIDEII/random_forest_prediction.py \
#   --input-root /path/to/project/87sub5000 \
#   --groups G1 G2 G3 G4