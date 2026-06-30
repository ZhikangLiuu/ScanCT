# Methodology

How both parts work, grounded in the actual scripts. For directory-level overviews see the two part
READMEs; this document covers the modeling and the practical gotchas.

## Why GUIDE trees

The goal is **interpretability**: a tree whose splits name specific surface-protein/RNA features and
thresholds, rather than a black-box score. All trees are fit with
[GUIDE](https://pages.stat.wisc.edu/~loh/guide.html) (Loh), version 43.0, driven by a generated
`input.txt` control file. GUIDE itself is an external binary (`/path/to/guide`) and is **not**
redistributed here.

A GUIDE run in this project always needs three inputs in a directory:

- a **CSV** of cells × features (+ a label column `Y`),
- a **`.dsc`** description file naming each column and its role (`d`=dependent, `n`=numeric,
  `s`=numeric split-only, `c`=categorical, `x`=exclude), and
- an **`input.txt`** control file selecting the model (e.g. classification, or `7 = logistic`),
  pruning, and output file names.

It emits `output.txt` (the fitted tree), `latex.tex` (a diagram), and a `pred.R` prediction function.

## Part 1 — RF-augmented scanCT2 logistic tree, cross-validated

The idea: let a **random forest** capture the multivariate signal as a single probability, hand that
probability to a **GUIDE logistic tree** as one more predictor, and check whether the interpretable
tree can match the forest on **held-out** folds.

The grid is **cell type** (`B`, `CD4T`, `CD8T`, `T`, `Mononuclear`) × **severity contrast**
(`G1`–`G4`), each split into **5 CV folds**. Per cell type × contrast × fold
(`cv_comparison/random_forest/run_rf_cv.py`, `SEED = 42`):

1. `RandomForestClassifier(n_estimators=100)` is trained on `train.csv` and scores both train and
   test. ADT marker columns (name contains `"adt"`) are mapped `+ -> 1`, `- -> 0`; categorical
   predictors are one-hot encoded with explicit train/test column alignment; `patient_id` is dropped
   from predictors to avoid identity leakage; NA rows are dropped.
2. The RF probability is injected into `train.csv` as a predictor (`add_rf_prob_to_guide2.py`).
3. GUIDE fits a **logistic** tree on the augmented training fold (`run_guide2.py`, option `7`).
4. The tree's `pred.R` is applied to the **held-out `test.csv`** (`cv_comparison/guide2/run_preds.sh`),
   producing `test_results.csv` (`node_id, actual, predicted`).
5. `compute_metrics.py` aggregates per fold/group into `results/metrics_summary.csv` (F1, AUC,
   precision, recall).

Because evaluation is on the held-out fold, the reported AUCs are honest out-of-sample numbers.
(An earlier iteration trained and scored on the full data and reported optimistic AUCs; that version
is intentionally not shipped.)

**Gotcha — hyphenated feature names.** GUIDE's generated `pred.R` breaks on R names with hyphens
(`HLA-DPA1`). `cv_comparison/guide2/fix_pred_r.py` and `update_pred_files.py` rewrite them to dots
(`HLA.DPA1`) and make each `pred.R` re-fix column names on read.

### Baselines

The scanCT2 tree is compared against five baselines (in `baselines_comparison/`): **Naive 1**
(logistic regression on demographics `Sex`+`Age_interval`, then a GUIDE regression tree on the
residual), **Naive 2** (GUIDE classification tree), **Naive 3** (GUIDE logistic tree with no node
regressors), **scanCT1** (GUIDE logistic tree with `Sex`/`Age` entered as node regressors — `.dsc`
role `f` vs Naive 3's `c`), and an in-sample **scanCT2**, plus a plain random forest. All share one
feature set (the `gen_data2.R` filter). **Caveat:** these baseline metrics are **in-sample**
(no train/test split; optimistic) — only the headline scanCT2 was re-run under cross-validation, so
the baseline table is a *relative* comparison, not on the same footing as `metrics_summary.csv`.

The **cross-validated** (out-of-sample) head-to-head of **scanCT2** vs **Random Forest** lives in
`cv_comparison/` — the full CV pipeline for both: `random_forest/run_rf_cv.py` trains the RF per fold
(its probability both seeds scanCT2 and serves as the standalone baseline), and `guide2/` stages, injects
the RF probability, fits the scanCT2 logistic tree, and scores it on the held-out folds. Over G1–G3 × 5
cell types the median AUC is ≈ RF 0.84 > scanCT2 0.70 — RF wins on raw AUC, scanCT2 trades some of it for
an interpretable tree. This is the honest counterpart to the in-sample baseline table above.

## Part 2 — applied pipeline

Upstream (`data_processing/`): the expression matrix is **preprocessed** (`1_preprocess.py`,
adaptive arcsinh transform), protein markers are then **batch-aligned** across subbatches
(`2_alignment.py`, peak detection/alignment), and markers are filtered (`3_marker_filter.py`).
Matrices are written as `.parquet` (`convert_h5ad_to_parquet.R` handles the `.h5ad` → `.parquet`
RNA conversion). Cell metadata and the 3-time-point tables come from `process.R` /
`process_3tp.R`, keyed by the `INCOVnnn-T{1,2,3}` blood draw.

The applied pipeline is **trimmed to its main analysis and that analysis's dependency chain only**:
`01_Moderate_recover_rate` → `02_rna_combine` → `03_combined_data_trees` → `04_process_protein` →
**`05_new_protein_label_trees`** (the main analysis). Earlier exploratory/robustness stages
(status-change, subtype trees, time-point trees, scaling, ternary severity, …) are *not* on this
chain and are not shipped. The upstream stages produce, in order: G1/G2 recovery-group membership
(`g1_patients.csv`, `g2_patients.csv`), RNA gene-expression parquets, per-cell-type
highly-variable-gene lists (`hvg_genes_<ct>.txt`), and a combined matrix of **binary (±1) protein
labels** inner-joined with **RNA HVG expression** (`04_process_protein/data_result/combined.parquet`,
columns `prot_*` and `rna_*`). For the per-stage data flow see `part2_covid_pipeline/README.md`; the
modeling that matters lives in stage 05.

### Stage 05 — delta-feature GUIDE classification trees

For each of 5 cell populations (`CD4T`, `CD8T`, `Monocytes`, `Bcells`, `AllT`; `AllT` pools the
T-cell subsets) `01_prepare_data.py` builds GUIDE classification inputs over **change-from-baseline
(delta) features**. Every feature — both `prot_*` (±1 protein labels) and `rna_*` (HVG expression) —
is recentred per cell as

```
X = cell_value − mean(that patient's cells at the reference time point)
```

so a tree splits on *how a cell has moved from its patient's own baseline*, not on absolute level.
Cells are restricted to the G1/G2 recovery patients; `Bad-cells` and healthy controls (samples with
no integer time point) are dropped, and RNA columns with zero delta-variance are removed (and, in
`within_g1`, intersected so both classes share the same feature set).

Two contrasts are built per cell type — **10 trees total**:

| Folder | Classes | Contrast | Reference time point |
|--------|---------|----------|----------------------|
| `within_g1/` | `stable` vs `recovery` | within slow (G1) recoverers: maintained-disease interval (T2 vs T1) vs the recovery transition (T3 vs T2) | **per-class** — `stable` deltas vs T1, `recovery` deltas vs T2 |
| `between/` | `G1` vs `G2` | recovery **speed**: slow vs fast recoverers, T2 cells | **shared** — both classes vs T1 |

**Gotcha — the reference time point differs between the two contrasts, and this changes how a split
is read.** In `between/` both classes are deltas against the same T1 baseline, so a split sign is a
genuine directional (G1-vs-G2) statement. In `within_g1/` the two classes are deltas against
*different* references (T1 for `stable`, T2 for `recovery`), so a split sign only says the feature
*distinguishes the two intervals* — it is **not** an up-/down-regulation claim. See
`05_new_protein_label_trees/tree_interpretation.md` §0 for the full framing.

`02_run_guide_trees.py` then drives GUIDE 43.0 on all 10 directories as **classification** trees
(option `1`), **no pruning** (option `3`), exhaustive split search, with the minimum node size set
per tree to `max(round(0.01 × n_cells), 50)` (1% of the cells, floor 50). `03_collect_latex.R`
compiles the 10 `latex.tex` diagrams.

**Post-hoc — `correlation_analysis/`.** Because the splits are dominated by RNA features, this step
correlates each split variable against all other (protein + RNA) features to surface which proteins
co-associate with a split. It is read-only — it does **not** alter the trees — and carries two
caveats: a protein absent from a node's top-correlates is *not* therefore uncorrelated, and
`r_partition` cannot discriminate proteins well under strongly imbalanced splits. See its README.

## Environments

| Env | Used by | Notes |
|-----|---------|-------|
| `part1_rf` | Part 1 | python 3.9 + scikit-learn for the RF; also has r-base to run `pred.R`. |
| `part2_py` | Part 2 | python data_processing + analyses `.py` (numpy/pandas/scipy/scikit-learn/pyarrow/matplotlib). |
| `r_env` | Part 2 | R prep, Seurat, arrow/parquet (R only). |
| `latex` | both | TeX Live 2023 (xetex) to render tree PDFs. |

**LaTeX gotcha.** The `latex` env ships TeX Live engines only; the extra `.sty` packages were
installed by hand into `~/texmf` and exposed via `TEXMFHOME`. Before compiling a tree:

```bash
export TEXMFHOME=/path/to/home/texmf
xelatex -interaction=nonstopmode latex.tex
```

Full pinned package lists are in `environments/*.yml`.
