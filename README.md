# Single-cell Tree-based Model for Genomic-Disease Association

Interpretable **decision-tree models** that relate single-cell surface-protein (ADT) and RNA
features to **COVID-19 disease severity / status**, built with
[GUIDE](https://pages.stat.wisc.edu/~loh/guide.html) (Loh's classification & regression trees).

The repository has two complementary parts:

| Part | Directory | What it is |
|------|-----------|-----------|
| **1 — Methods / benchmark** | [`part1_guide_tree_methods/`](part1_guide_tree_methods/) | A cross-validated benchmark of a **scanCT2 logistic tree that ingests a random-forest probability as a predictor**, evaluated against baselines. The methodological core, on held-out test folds. |
| **2 — Applied pipeline** | [`part2_covid_pipeline/`](part2_covid_pipeline/) | The applied study, centered on its **main analysis, stage [`05_new_protein_label_trees`](part2_covid_pipeline/analyses/05_new_protein_label_trees/)** (binary protein + RNA HVG delta-feature GUIDE trees for COVID-19 recovery contrasts). `analyses/` is trimmed to stage 05 plus the upstream stages that produce its inputs (`01`, `02`, `03`, `04`). |

> **Goal:** find interpretable, cell-type-resolved single-cell signatures that separate COVID-19
> severity groups (healthy / mild / severe) and disease status (baseline / acute / convalescent),
> using decision trees rather than black-box classifiers.

---

## Repository structure

```
.
├── README.md                     # this file
├── LICENSE                       # All rights reserved — review only (code only; data has its own terms)
├── CITATION.cff
├── .gitignore
├── environments/                 # conda environment.yml for each env used
│   ├── part1_rf.yml              #   Part 1: python RF (scikit-learn) + R for GUIDE pred.R
│   ├── part2_py.yml              #   Part 2: python data_processing + analyses .py
│   ├── r_env.yml                 #   Part 2: R prep / Seurat / arrow
│   └── latex.yml                 #   GUIDE latex.tex tree rendering (xetex)
├── docs/
│   └── methodology.md            # how both parts work, grounded in the actual code
├── part1_guide_tree_methods/     # Part 1 — see its README
│   ├── cv_comparison/            # scanCT2 vs Random Forest, cross-validated (full CV pipeline for both)
│   ├── baselines_comparison/     # the 5 comparison methods (naive1-3, scanCT1/2) — in-sample
│   ├── examples/                 # zero-dependency synthetic demo of the wiring
│   └── results/                  # aggregate metrics_summary.csv (shipped) + results/README
└── part2_covid_pipeline/         # Part 2 — see its README
    ├── data_processing/          # upstream alignment / preprocessing / parquet conversion
    ├── analyses/                 # 5 numbered stages (scripts only)
    ├── data/README.md            # data inventory + how to obtain (no data shipped)
    ├── examples/                 # zero-dependency synthetic demo
    └── results/README.md         # expected outputs
```

---

## Dependencies

Four conda environments are used. Recreate any of them with:

```bash
conda env create -f environments/part1_rf.yml   # Part 1 (python RF + R for pred.R)
conda env create -f environments/part2_py.yml    # Part 2 (python data_processing + analyses .py)
conda env create -f environments/r_env.yml       # Part 2 (R prep / Seurat / arrow)
conda env create -f environments/latex.yml        # tree PDF rendering
```

Key packages (each `*.yml` lists only the direct dependencies):

| Env | Key packages |
|-----|--------------|
| `part1_rf` | python 3.9, scikit-learn 1.6, pandas 2.3, numpy 2.0, r-base 4.3, r-caret |
| `part2_py` | python 3.9, numpy, pandas, scipy, scikit-learn, pyarrow, matplotlib |
| `r_env`    | r-base 4.2, r-seurat, r-arrow, r-hdf5r, r-dplyr/tidyr, r-data.table |
| `latex`    | TeX Live 2023 (xetex). Note: extra `.sty` packages were installed by hand into `~/texmf` (`TEXMFHOME`); see `docs/methodology.md`. |

**External tool — GUIDE (not redistributed here).** All trees are fit with Wei-Yin Loh's
**GUIDE** (version 43.0), a free closed-source binary. Download it from
<https://pages.stat.wisc.edu/~loh/guide.html> and point the scripts at it (see placeholders below).
This repo ships only the `input.txt` templates and wrapper scripts that drive GUIDE.

---

## Placeholder reference

All private cluster paths, usernames, and patient identifiers have been replaced with literal
placeholders. Set them to your own values before running:

| Placeholder | Set it to |
|-------------|-----------|
| `/path/to/project` | The repository root after you clone it. |
| `/path/to/project_root` | The parent data root that held the upstream `data/COVID19_cohort/` inputs. |
| `/path/to/guide` | The GUIDE executable you downloaded. |
| `/path/to/conda/envs/<env>` | Your conda env prefix (e.g. `part1_rf`, `r_env`, `latex`). |
| `/path/to/conda/envs/py_env` | The Part 2 python env (create from `part2_py.yml`). |
| `/path/to/home` | Your home directory (e.g. for `~/texmf`, `~/bin`). |
| `/path/to/aspera` | Your local Aspera Connect install (Part 2, RNA download). |
| `/path/to/ghostscript/gs` | A `gs` binary used when compiling tree PDFs. |
| `SAMPLE_ID` / `INCOVnnn` | A patient/sample identifier from the public INCOV cohort. |

---

## Quick start

Both parts assume you have already produced the per-fold or per-tree input CSVs (Part 1) or the
preprocessed `.parquet` matrices (Part 2). The **wiring** between stages is:

**Part 1 (cross-validated benchmark)**

```
cv_comparison/random_forest/run_rf_cv.py   # RF with 5-fold CV -> results_rf/<Cell>/<Group>/foldX/rf_predictions_{train,test}.csv
cv_comparison/guide2/copy_rf_data.py          # stage train/test into GUIDE2/<Cell>/<Group>/foldX/
cv_comparison/guide2/copy_and_modify_dsc.py   # write the matching .dsc description files
cv_comparison/guide2/add_rf_prob_to_guide2.py # inject the RF probability as a GUIDE predictor (into train.csv)
cv_comparison/guide2/run_guide2.py            # fit a GUIDE logistic tree per fold (writes pred.R)
cv_comparison/guide2/run_preds.sh             # apply each pred.R to its held-out test.csv -> test_results.csv
cv_comparison/guide2/compute_metrics.py       # aggregate -> results/metrics_summary.csv
cv_comparison/compare_cv_methods.py           # scanCT2 vs RF -> cv_comparison/results/cv_comparison.csv
```

See [`part1_guide_tree_methods/README.md`](part1_guide_tree_methods/README.md) and the
[runnable demo](part1_guide_tree_methods/examples/).

**Part 2 (applied pipeline)** — main analysis is **stage 05**:

```
data_processing/              1_preprocess.py / 2_alignment.py / 3_marker_filter.py / convert_h5ad_to_parquet.R  -> data/*.parquet
analyses/01,02,03,04/         recovery groups, RNA expression, HVG lists, binary protein labels ─┐ (upstream)
analyses/05_new_protein_label_trees/   <- MAIN                                                   │
    01_prepare_data.py        delta features (±1 protein + RNA HVG)  <───────────────────────────┘
    02_run_guide_trees.py     GUIDE classification trees (within_g1 / between × 5 cell types)
    03_collect_latex.R        compiled tree figures
```

See [`part2_covid_pipeline/README.md`](part2_covid_pipeline/README.md) and the
[stage-05 README](part2_covid_pipeline/analyses/05_new_protein_label_trees/README.md).

---

## Data availability

No patient-level data is included because of the data privacy. Part 2 uses the **ISB–Swedish COVID-19 (INCOV) cohort** single-cell
CITE-seq data and the public **ArrayExpress E-MTAB-10129** RNA libraries. See
[`part2_covid_pipeline/data/README.md`](part2_covid_pipeline/data/README.md) for the full inventory,
dimensions, and how to obtain each input.

## License & citation

**For review only — all rights reserved.** No license is granted; this repository is shared solely for
peer review / evaluation (see [`LICENSE`](LICENSE)). Do not use, copy, modify, or redistribute any part
without the authors' prior written permission. If you reference this work, please also cite GUIDE (Loh)
and the original INCOV cohort publication (see [`CITATION.cff`](CITATION.cff)).
