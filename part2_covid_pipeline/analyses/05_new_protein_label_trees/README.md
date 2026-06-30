# 05 — New protein-label trees  ★ main analysis of Part 2

This is the **canonical, culminating analysis** of the COVID-19 pipeline. The upstream stages kept in
this repo (`01` → `02` → `03` → `04`) build up the recovery groups, RNA features, and binary protein
labels; stage 05 ties them together into the final models that are interpreted in the manuscript.
(The original study had further exploratory/robustness stages that are not part of this dependency
chain and are omitted here for clarity.)

## What it does

For each of 5 cell populations — `CD4T`, `CD8T`, `Monocytes`, `Bcells`, `AllT` — it fits a **GUIDE
classification tree** on **change-from-baseline (delta) features** that combine:

- **binary surface-protein labels (±1)** from [`../04_process_protein/`](../04_process_protein/)
  (`combined.parquet`, `prot_*` columns), and
- **RNA highly-variable-gene expression** using the HVG lists from
  [`../03_combined_data_trees/`](../03_combined_data_trees/) (`hvg_genes_<celltype>.txt`, `rna_*` columns).

Every feature is a **per-cell delta**: `X = cell_value − mean(that patient's reference-timepoint
cells)`. Patients are restricted to the G1/G2 recovery groups defined in
[`../01_Moderate_recover_rate/`](../01_Moderate_recover_rate/) (`g1_patients.csv`, `g2_patients.csv`);
`Bad-cells` are dropped; zero-variance RNA columns are removed.

Two contrasts are built per cell type (**10 trees total**):

| Folder | Classes | Contrast | Reference |
|--------|---------|----------|-----------|
| `within_g1/` | `stable` vs `recovery` | Within slow (G1) recoverers: maintained-disease interval (T1→T2) vs the Moderate→Mild recovery transition (T2→T3) | each class uses its **own** reference timepoint |
| `between/` | `G1` vs `G2` | Recovery **speed**: slow (still Moderate at T2) vs fast (Mild by T2) | shared T1→T2 reference |

> **Important asymmetry:** in `within_g1/` the two classes use different reference timepoints, so a
> split sign is *not* an up/down-regulation statement — the marker only *distinguishes the intervals*.
> In `between/` both classes share the T1→T2 reference, so directional (G1 vs G2) statements are made
> at face value. See `tree_interpretation.md` §0 for the full framing.

## Files

| File | Role |
|------|------|
| `01_prepare_data.py` | Build `within_g1/<ct>/tree_input.csv` + `.dsc` and `between/<ct>/...` (delta features, ±1 protein + RNA HVG). |
| `02_run_guide_trees.py` | Drive GUIDE on all 10 directories — **classification** trees, no pruning, min node size set per analysis (`output.txt`, `latex.tex`, `pred.R`). |
| `03_collect_latex.R` | Gather/compile the 10 `latex.tex` tree diagrams. |
| `correlation_analysis/` | Post-hoc: for each **split node**, correlate the split variable against all other (protein + RNA) features to see which proteins co-associate with the (mostly RNA) splits. **Does not modify the trees.** See its README — note the two caveats (a protein absent from top-30 is *not* uncorrelated; `r_partition` cannot discriminate proteins under imbalanced splits). |
| `tree_interpretation.md` | Analytical, per-tree biological interpretation of all 10 trees (with the critical framing of what Y means in each folder). |
| `tree_narrative.md` | Manuscript-register narrative; χ² are 1-df root statistics from `output.txt`, ρ are partial within-patient Spearman from `correlation_analysis/`. |
| `bio_interpretation_prompt.md`, `narrative_interpretation_prompt.md` | The prompts used to produce the two interpretation docs (kept for provenance; note `tree_interpretation.md` §0 flags where the bio prompt describes a *different* analysis). |

## Inputs it depends on (upstream stages)

```
01_Moderate_recover_rate/g1_patients.csv, g2_patients.csv   # recovery-group membership
03_combined_data_trees/hvg_genes_<celltype>.txt             # RNA HVG feature lists
04_process_protein/data_result/combined.parquet             # prot_* (±1) + rna_* per cell
data/raw_data/cell_metadata_combined.csv                    # patient / timepoint / cell_type
```

## Run

```bash
conda activate part2_py      # see ../../environments/part2_py.yml
# from the covid_data_fromtian/ root, with data/*.parquet already produced:
python 05_new_protein_label_trees/01_prepare_data.py     # -> tree_input.csv/.dsc (10 dirs)
python 05_new_protein_label_trees/02_run_guide_trees.py  # needs the GUIDE binary at /path/to/guide
Rscript 05_new_protein_label_trees/03_collect_latex.R    # compile tree figures
# optional post-hoc:
python 05_new_protein_label_trees/correlation_analysis/01_split_correlations.py
```

The generated per-tree artifacts (`output.txt`, `latex.tex`, `pred.R`, `tree_input.csv/.dsc`) are
data-derived and are **not** committed (see the repo `.gitignore`).
