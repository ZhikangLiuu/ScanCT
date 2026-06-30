# Stage 03 — combined-data trees & HVG selection

Selects **highly-variable genes (HVG)** per cell type from the RNA expression, then builds the
combined-data GUIDE trees. The HVG lists (`hvg_genes_<celltype>.txt`) are the RNA feature sets that
stage 04 and the main stage 05 consume.

## Scripts

| Script | Role |
|--------|------|
| `00_select_hvg.R` | HVG selection, **manual VST** (loess dispersion, no Seurat dependency). |
| `00_select_hvg_seurat.R` | HVG selection, **Seurat** `FindVariableFeatures(vst)`. |
| `01_prepare_data.R` | Builds per-cell-type tree input from the HVG list + RNA + labels. |
| `02_run_guide_trees.py` | Runs GUIDE on each cell type. |
| `03_collect_latex.py` | Gathers/compiles the tree diagrams. |

Both `00_*` scripts apply the same low-expression filter (gene total ≥ 20) then take the **top 2000**
genes by VST-standardized variance; they differ only in implementation (manual loess vs Seurat).

## HVG output layout

The **canonical HVG lists are the Seurat ones** (`00_select_hvg_seurat.R`). They are written as the root
`hvg_genes_<celltype>.txt` and are what downstream consumers read (`01_prepare_data.R` here, and stage 05's
`01_prepare_data.py`). The shipped trees were built from this Seurat set.

- Root `hvg_genes_*.txt` — **canonical**, Seurat `FindVariableFeatures(vst)` output (`00_select_hvg_seurat.R`).
- `00_hvg_noseurat/hvg_genes_*.txt` — the manual-VST variant (`00_select_hvg.R`), kept for comparison.
  `00_select_hvg.R` writes into that subdir (its own output dir), so it **no longer clobbers** the
  canonical root set.
