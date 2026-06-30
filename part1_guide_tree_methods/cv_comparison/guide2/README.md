# scanCT2 — cross-validated pipeline

scanCT2 is a **GUIDE logistic tree that ingests the random-forest probability as a predictor**, fit
and evaluated per cross-validation fold. The random forest itself is in
[`../random_forest/`](../random_forest/) (`run_rf_cv.py`); this folder stages its output, injects the
probability, fits the tree, and scores it on the held-out test fold.

## Steps (per `CellType/Group/foldX`)

| # | Script | Does |
|---|--------|------|
| 1 | `copy_rf_data.py` | stage the RF `train`/`test` CSVs into the GUIDE2 fold tree |
| 2 | `copy_and_modify_dsc.py` | write the matching `.dsc` (GUIDE column-type file) |
| 3 | `add_rf_prob_to_guide2.py` | inject the RF probability column into `train.csv` |
| 4 | `run_guide2.py` | fit a GUIDE **logistic** tree (option `7=logistic`) → `output.txt`, `pred.R` |
| 5 | `run_preds.sh` | apply each `pred.R` to its held-out `test.csv` → `test_results.csv` |
| 6 | `compute_metrics.py` | aggregate all `test_results.csv` → scanCT2 CV metrics |

Helpers: `fix_pred_r.py` rewrites hyphenated names (`HLA-DPA1 → HLA.DPA1`) so the generated `pred.R`
runs; `update_pred_files.py` adds the on-read column fix and the prediction-save code (both called by
`run_preds.sh`). `test_guide_single.py` runs GUIDE on one fold for debugging.

## Output

Each fold gets `test_results.csv` (`node_id, actual, predicted`); `compute_metrics.py` rolls these up
(F1, AUC, precision, recall) — the scanCT2 column of the comparison in
[`../results/`](../results/) and the shipped [`../../results/metrics_summary.csv`](../../results/metrics_summary.csv).

## Run

```bash
conda activate part1_rf
# random forest first (../random_forest/run_rf_cv.py), then:
python copy_rf_data.py
python copy_and_modify_dsc.py
python add_rf_prob_to_guide2.py
python run_guide2.py        # needs the GUIDE binary at /path/to/guide
bash   run_preds.sh
python compute_metrics.py
```

Troubleshooting (`object 'CD2_adt' not found`, or `differing number of rows`): confirm `run_preds.sh`
completed so each `pred.R` has the column-fix line after `read.csv()` and `test.csv` has the expected
columns.
