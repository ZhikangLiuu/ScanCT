# Part 2 — COVID-19 single-cell GUIDE-tree pipeline

The applied study. Starting from raw single-cell surface-protein (ADT) and RNA data of the
**ISB–Swedish COVID-19 (INCOV) cohort**, it preprocesses and batch-aligns the data, then builds
**GUIDE decision trees** across many cell types, time points, and severity/status contrasts to find
interpretable single-cell signatures of COVID-19.

No data is shipped — see [`data/README.md`](data/README.md) for the inventory and how to obtain it.

## ★ Main analysis: stage 05

The **canonical analysis is [`analyses/05_new_protein_label_trees/`](analyses/05_new_protein_label_trees/)**.
It is the culmination that the rest of the pipeline builds toward: GUIDE **classification trees** on
**change-from-baseline (delta) features** combining **binary surface-protein labels (±1)** with
**RNA highly-variable-gene** expression, for two recovery contrasts (`within_g1`: maintained-disease
vs recovery transition; `between`: slow G1 vs fast G2 recoverers) across 5 cell types — **10 trees**,
each with a written biological interpretation. Start there.

For clarity, `analyses/` contains **only stage 05 and the upstream stages that produce its inputs**
(`01`, `02`, `03`, `04`). The original study had further exploratory and robustness stages
(status-change, ridge plots, subtype trees, time-point trees, scaling/ternary variants, …); those are
not part of stage 05's dependency chain and are omitted here.

## Two layers

```
data_processing/   # upstream: raw -> aligned, preprocessed .parquet matrices
analyses/          # stage 05 (main) + the stages that feed it (01, 02, 03, 04)
```

### `data_processing/` — upstream data prep

| Script | Role |
|--------|------|
| `1_preprocess.py` | Step 1 — build the preprocessed expression matrix (adaptive arcsinh transform). |
| `2_alignment.py` | Step 2 — batch-align protein markers across subbatches (peak detection / alignment); reads step 1's output. |
| `3_marker_filter.py` | Step 3 — filter markers by peak/expression criteria; reads step 2's peak summary. |
| `check_cluster_proportions.py` | QC cluster proportions per patient. |
| `ridge_plots.py` | Ridge-plot QC of marker distributions. |
| `convert_h5ad_to_parquet.R` | Convert the upstream `.h5ad` to `.parquet`. |
| `process.R`, `process_3tp.R` | Build per-cell metadata / 3-timepoint tables (the `INCOVnnn-T{1,2,3}` blood-draw key). |
| `compute_correlations.py` | Feature/marker correlation computation. |
| `compile.sh`, `latex_compile.sh` | Helpers to batch-compile GUIDE `latex.tex` tree diagrams. |

Outputs feed `data/*.parquet` (e.g. `arcsinh_adtnorm.parquet`, `arcsinh_kmeans_align.parquet`,
`metadata.parquet`), which every analysis stage reads.

### `analyses/` — stage 05 and its dependency chain

The stages run in dependency order; each produces an input the next consumes, ending at the main
stage 05:

```
01_Moderate_recover_rate   g1_patients.csv, g2_patients.csv   (recovery-group membership)
        │
02_rna_combine             RNA gene-expression parquets       (downloaded from ArrayExpress E-MTAB-10129)
        │
03_combined_data_trees     hvg_genes_<celltype>.txt           (RNA highly-variable-gene lists; reads 01 + data)
        │
04_process_protein         data_result/combined.parquet       (binary ±1 protein labels ⨝ RNA HVG; reads 02 + 03)
        │
05_new_protein_label_trees ★ MAIN                             (delta-feature GUIDE classification trees; reads 01 + 03 + 04)
```

| Stage | Role in the chain |
|-------|-------------------|
| `01_Moderate_recover_rate` | Defines the **G1 (slow) / G2 (fast) recovery groups** from moderate-severity patients → `g1_patients.csv`, `g2_patients.csv`. |
| `02_rna_combine` | Matches & extracts **RNA** gene expression; downloads the GEX libraries from ArrayExpress **E-MTAB-10129** (`download_gex_wget.sh`, aspera script). |
| `03_combined_data_trees` | Selects **highly-variable genes** per cell type → `hvg_genes_*.txt` (the RNA feature lists stage 05 uses). |
| `04_process_protein` | Builds **binary (±1) protein labels** and inner-joins them with the RNA HVG expression → `data_result/combined.parquet`. |
| **`05_new_protein_label_trees`** ★ | **Main analysis** — binary protein (±1) + RNA HVG **delta-feature** GUIDE classification trees for `within_g1` / `between` recovery contrasts × 5 cell types (10 trees); `correlation_analysis/` + biological-interpretation notes. See its [README](analyses/05_new_protein_label_trees/README.md). |

> Several stages carry `.md` notes (`PLAN.md`, `PREPROCESSING_NOTES.md`, `tree_interpretation.md`,
> `tree_narrative.md`) describing intent and the biological reading — read those alongside the scripts.

## Run a stage

```bash
conda env create -f ../environments/part2_py.yml   # Python: data_processing + analyses .py
conda env create -f ../environments/r_env.yml      # R: prep / Seurat / arrow
conda env create -f ../environments/latex.yml      # tree PDF rendering

# data prep must have produced data/*.parquet first (see data/README.md and data_processing/)
# main analysis (stage 05); upstream stages 01 -> 02 -> 03 -> 04 must have run first
cd analyses/05_new_protein_label_trees
conda activate part2_py
python  01_prepare_data.py         # -> within_g1/<ct>/ + between/<ct>/ tree_input.csv + .dsc
python  02_run_guide_trees.py      # needs the GUIDE binary at /path/to/guide
conda activate r_env
Rscript 03_collect_latex.R         # gather/compile the 10 tree diagrams
```

For a zero-dependency taste of the prepare → GUIDE-input step, see [`examples/`](examples/).
