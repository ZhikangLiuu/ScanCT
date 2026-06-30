# Baselines — in-sample method comparison

The five comparison methods that the **scanCT2 (RF-probability) tree** is benchmarked against, plus
the plain random forest. This is the **exploratory, in-sample** comparison.

> ## ⚠ These numbers are IN-SAMPLE — not comparable to the main Part 1 metrics
> Every method here was trained **and** scored on the full data (no train/test split), so the AUCs
> are **optimistic** (≈ 0.85–0.92). They are kept for the relative method comparison only. The
> honest, **cross-validated** scanCT2 result lives in the CV pipeline
> ([`../cv_comparison/`](../cv_comparison/) → [`../results/metrics_summary.csv`](../results/metrics_summary.csv),
> AUC ≈ 0.61–0.78). **Do not** read the two side by side as if on the same footing.

## The methods

Grid: cell type (`B`, `CD4T`, `CD8T`, `Mononuclear`, `T`) × severity contrast (`G1`–`G3`; `G1` =
healthy vs non-healthy, `G2` = healthy vs asymptomatic+mild, `G3` = healthy vs critical+severe).

| Method | Folder | What it fits |
|--------|--------|--------------|
| **Naive 1** | `naive1/` | Two-stage: logistic regression on **demographics only** (`Sex` + `Age_interval`) → residual `ε = Y − p_z`; a GUIDE **regression tree** then models `ε` from the single-cell features; final score `p_final = p_z + ε̂`. |
| **Naive 2 (Classification)** | `naive2_classification/` | GUIDE **classification** tree on the single-cell features (`input.txt` option `1=classification`). |
| **Naive 3 (Logistic)** | `naive3_logistic/` | GUIDE **logistic** tree (`2=regression` + `7=logistic`); `Sex`/`Age` enter as `.dsc` role `c` (split candidates), so node models carry **no regressors**. |
| **scanCT1** | `guide1/` | Same GUIDE logistic-tree settings as Naive 3, **but** `Sex`/`Age` get `.dsc` role **`f`** → the node logistic regressions **adjust for demographics**. |
| **scanCT2** (in-sample) | `guide2_insample/` | GUIDE logistic tree **with the random-forest predicted probability injected as a predictor** (`prob_*`, `.dsc` role `e`). This is the in-sample twin of the shipped CV scanCT2 in [`../`](../). |
| Random forest | (in `guide2_insample/random_forest_prediction.py`) | Plain `RandomForestClassifier(n_estimators=100)`; its probabilities both feed scanCT2 and serve as a standalone RF baseline (`results/rf_results_detailed.csv`). |

### Two distinctions worth stating plainly (verified against the code)

- **scanCT1 vs Naive 3** use the *same* GUIDE logistic-tree configuration — the run scripts are
  identical except their data dir. The only difference is the **`.dsc` role of `Sex`/`Age_interval`**:
  `f` (regressor in the node models) for scanCT1, `c` (split-only, no regressor) for Naive 3. This is
  a `.dsc` choice, not a script flag; `gen_data2.R` writes a default role and the scanCT1 variant
  promotes `Sex`/`Age` to `f`.
- **Naive 1** is *not* a plain logistic regression — it is a demographics-only logistic regression
  **plus a tree on its residuals** (see the table). It measures what the single-cell features add
  *beyond* age and sex.

## Shared feature set

All methods consume the **same variables**. `gen_data2.R` is the only feature-filtering step (per
cell type it drops `MTRNR2L8, MTRNR2L12, MT-ND6, MT-CO3, MT-CYB` + a few cell-type ADT markers, e.g.
`CD3_adt`/`CD4_adt` for CD4T). Naive 1 and scanCT2 ran on a byte-identical copy of that same
`87sub5000` data, so the comparison is on one consistent feature set.

## Files

```
baselines_comparison/
├── gen_data2.R                    # shared data prep: RDS -> per cell-type/group CSV + .dsc (the feature filter)
├── naive1/
│   ├── process_logistic_regression.py   # stage 1: demographics LR, write residual Y
│   ├── write_dsc_files_naive1_new.py    # stage 2 prep: .dsc with Sex/Age removed
│   ├── run_guide_naive1.py              # stage 2: GUIDE regression tree on the residual
│   └── compute_metrics_naive1.py        # stage 3: p_final = p_z + ε̂, then AUC/F1/...
├── naive2_classification/run_guide_class.py
├── naive3_logistic/run_guide_logistic.py
├── guide1/run_guide_GUIDE_I.py
├── guide2_insample/
│   ├── random_forest_prediction.py      # RF; writes <group>_with_rf_predictions.csv (+ prob_*)
│   ├── write_dsc_files.py               # .dsc for the RF-augmented data (prob_* -> role e)
│   └── compute_metrics_guideII.py       # reads GUIDE nods_infor.txt -> guideii_metrics.csv
├── compare_all_methods.py         # merges the per-method metric CSVs -> results/all_methods_comparison.csv + boxplot
└── results/
    ├── all_methods_comparison.csv       # final aggregate (Method × CellType × Group: AUC/F1/Precision/Recall)
    ├── methods_comparison_boxplot.png   # shipped figure
    ├── combined_metrics_5.19.csv        # per-method inputs to the aggregator (tree baselines)
    ├── guideii_metrics.csv              # scanCT2 (in-sample)
    ├── naive1_metrics.csv               # Naive 1
    └── rf_results_detailed.csv          # random forest (per fold)
```

## Wiring

```
gen_data2.R                         -> 87sub5000/<cell>/<group>/{*.csv,*.dsc}   (shared data + feature filter)

# tree baselines (copy the prepared data into one dir per method, then run GUIDE):
naive2_classification/run_guide_class.py        # classification tree
naive3_logistic/run_guide_logistic.py           # logistic tree, Sex/Age = c
guide1/run_guide_GUIDE_I.py                      # logistic tree, Sex/Age = f  (edit the .dsc roles accordingly)

# naive 1 (three stages):
naive1/process_logistic_regression.py -> naive1/write_dsc_files_naive1_new.py -> naive1/run_guide_naive1.py -> naive1/compute_metrics_naive1.py

# guide 2 (in-sample):
guide2_insample/random_forest_prediction.py -> guide2_insample/write_dsc_files.py -> (run GUIDE) -> guide2_insample/compute_metrics_guideII.py

# finally:
compare_all_methods.py              # -> results/all_methods_comparison.csv + methods_comparison_boxplot.png
```

Each GUIDE step needs the external **GUIDE** binary (`./guide`; download from
<https://pages.stat.wisc.edu/~loh/guide.html>, not redistributed). Python deps are the Part 1
`part1_rf` env (see [`../../environments/part1_rf.yml`](../../environments/part1_rf.yml)).
