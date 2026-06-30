# Part 1 — scanCT2 logistic tree with a random-forest predictor (cross-validated benchmark)

This part benchmarks an interpretable tree that **combines a random forest with a GUIDE logistic
tree**: a random forest is trained per cross-validation fold, its predicted probability is added as
an extra predictor, and a **GUIDE logistic-regression tree** is then fit and evaluated on the
held-out test fold. Metrics are therefore **out-of-sample**.

This is the canonical, cross-validated version of the method (earlier in-sample iterations are not
shipped — see the "Research lineage" section of the top-level README).

## Pipeline / wiring

Each cell type (`B`, `CD4T`, `CD8T`, `T`, `Mononuclear`) × severity contrast (`G1`–`G4`) is split
into 5 CV folds. For every `foldX`:

| Step | Script | Reads | Writes |
|------|--------|-------|--------|
| 1. RF with CV | `cv_comparison/random_forest/run_rf_cv.py` | `foldX/{train,test}.csv` | `results_rf/<Cell>/<Group>/foldX/rf_predictions_{train,test}.csv` (+ importances) |
| 2. Stage data | `cv_comparison/guide2/copy_rf_data.py` | RF predictions | `GUIDE2/<Cell>/<Group>/foldX/{train,test}.csv` |
| 3. Description | `cv_comparison/guide2/copy_and_modify_dsc.py` | the staged CSVs | `GUIDE2/.../foldX/train.dsc` (GUIDE column-type file) |
| 4. Inject RF prob | `cv_comparison/guide2/add_rf_prob_to_guide2.py` | `rf_predictions_train.csv` | updates `train.csv` (adds the RF probability column) |
| 5. Fit tree | `cv_comparison/guide2/run_guide2.py` | `train.csv` + `train.dsc` | GUIDE logistic tree + `pred.R` per fold |
| 6. Predict on test | `cv_comparison/guide2/run_preds.sh` | each `pred.R`, `test.csv` | `test_results.csv` (`node_id, actual, predicted`) |
| 7. Aggregate | `cv_comparison/guide2/compute_metrics.py` | all `test_results.csv` | [`results/metrics_summary.csv`](results/metrics_summary.csv) |

Key details, grounded in the code:

- **`run_rf_cv.py`** — `RandomForestClassifier(n_estimators=100)`, global `SEED = 42`. ADT marker
  columns containing `"adt"` are mapped `+ -> 1`, `- -> 0`; `patient_id` is explicitly dropped from
  predictors; categorical predictors are one-hot encoded with train/test column alignment; rows with
  NA are dropped.
- **`run_guide2.py`** — drives the GUIDE binary at `/path/to/guide` with an `input.txt` template
  configured for a **logistic regression tree** (GUIDE option `7 = logistic`).
- **`cv_comparison/guide2/`** — `fix_pred_r.py` rewrites hyphenated feature names (`HLA-DPA1 -> HLA.DPA1`)
  so the generated `pred.R` runs in R; `update_pred_files.py` makes each `pred.R` fix column names on
  read and save predictions; `run_preds.sh` orchestrates fixing + executing every `pred.R` on its
  `test.csv`. See `cv_comparison/guide2/README.md`.
- **`random_forest/extract_rf_results.py`** — collects RF fold metrics. **`random_forest/remove_patient_id.py`**
  — strips the `patient_id` column from CSVs (a privacy/leak-prevention helper).

All of the above live under [`cv_comparison/`](cv_comparison/) — `random_forest/` (the RF) and
`guide2/` (the scanCT2 build + pred-on-test).

## Run it

```bash
conda env create -f ../environments/part1_rf.yml
conda activate part1_rf

# 1. random forest, 5-fold CV
python cv_comparison/random_forest/run_rf_cv.py   # adjust input/output roots inside the script first

# 2-5. stage data, write .dsc, inject RF probability, fit GUIDE logistic trees
python cv_comparison/guide2/copy_rf_data.py
python cv_comparison/guide2/copy_and_modify_dsc.py
python cv_comparison/guide2/add_rf_prob_to_guide2.py
python cv_comparison/guide2/run_guide2.py         # needs the GUIDE binary at /path/to/guide

# 6-7. predict on held-out test folds and aggregate metrics
bash   cv_comparison/guide2/run_preds.sh
python cv_comparison/guide2/compute_metrics.py
```

For a zero-dependency illustration of the data shapes and wiring (no GUIDE binary needed), see
[`examples/`](examples/).

## Baselines (in-sample comparison)

[`baselines_comparison/`](baselines_comparison/) holds the **five methods the scanCT2 tree is
benchmarked against** — `Naive 1` (demographics-only logistic regression + tree on residuals),
`Naive 2` (GUIDE classification tree), `Naive 3` (GUIDE logistic tree), `scanCT1` (GUIDE logistic
tree with demographics as node regressors), and the in-sample `scanCT2` — plus a plain random forest,
with the aggregate comparison table and figure.

> ⚠ Those baseline numbers are **in-sample** (no train/test split; optimistic AUC ≈ 0.85–0.92) and
> are **not** directly comparable to the cross-validated `results/metrics_summary.csv` below. See
> [`baselines_comparison/README.md`](baselines_comparison/README.md).

## Results

`results/metrics_summary.csv` is the shipped, aggregate output (per cell type × group: F1, AUC,
precision, recall; counts only, no patient identifiers). See [`results/README.md`](results/README.md).

## Cross-validated comparison (scanCT2 vs Random Forest)

The whole Part-1 CV pipeline lives in [`cv_comparison/`](cv_comparison/): `random_forest/` (the RF, via
`run_rf_cv.py`) and `guide2/` (the scanCT2 build + pred-on-test). `compare_cv_methods.py` puts the two
out-of-sample methods side by side — `results/cv_comparison.csv` (median AUC ≈ RF 0.84 > scanCT2 0.70):
the random forest wins on raw AUC, scanCT2 trades some of it for an interpretable tree. This is the
honest counterpart to the in-sample `baselines_comparison/` above. See
[`cv_comparison/README.md`](cv_comparison/README.md).
