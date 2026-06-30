"""
Create combined protein-label + RNA dataset.

Steps:
  1. Load z-scored protein matrix, remove 17 markers, apply valley=0 → -1/+1 labels
  2. Build HVG union from 5 cell-type HVG lists
  3. Load RNA expression (467 parquets), keep only HVG union columns
  4. Inner-join protein labels + RNA on cell_id
  5. Save to 04_process_protein/data_result/

Run (from covid_data_fromtian/):
  LD_PRELOAD=/path/to/conda/pkgs/libstdcxx-14.2.0-hc0a3c3a_1/lib/libstdc++.so.6 \
  /path/to/conda/envs/py_env/bin/python3 \
  04_process_protein/create_combined_dataset.py
"""

import os
import glob
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pyarrow as pa

BASE    = os.path.dirname(os.path.abspath(__file__))
ROOT    = os.path.dirname(BASE)
OUT_DIR = os.path.join(BASE, "data_result")
os.makedirs(OUT_DIR, exist_ok=True)

# ── paths ──────────────────────────────────────────────────────────────────────
PROT_NPY  = os.path.join(BASE, "expression_adaptive_arcsinh_batch_zscore.float32.npy")
MARKERS_F = os.path.join(BASE, "markers.txt")
META_F    = os.path.join(ROOT, "data/raw_data/cell_metadata_combined.csv")
HVG_DIR   = os.path.join(ROOT, "03_combined_data_trees")
RNA_DIR   = os.path.join(ROOT, "02_rna_combine/rna_expression")

# 17 markers to remove (same list as 04_tree/remove_timepoint_unimodal/)
REMOVE_MARKERS = {
    "B7-H4", "CD1D-1", "CD11A", "CD27-1", "CD29", "CD44-1", "CD66A-C-E",
    "CD70-1", "CD85J_ILT2", "CD86-1", "CD98", "HLA-A2", "TCR-G-D",
    "Mouse_IgG1_Isotype-Control", "Mouse_IgG2a_Isotype-Control",
    "Mouse_IgG2b_Isotype-Control", "Rat_IgG2b_Isotype-Control",
}

# ── Step 1: protein labels ─────────────────────────────────────────────────────
print("Step 1: loading protein matrix and applying labels...", flush=True)

markers = open(MARKERS_F).read().strip().split("\n")
prot_arr = np.load(PROT_NPY)                   # (889838, 192) float32
print(f"  Loaded protein matrix: {prot_arr.shape}", flush=True)

keep_mask = [m not in REMOVE_MARKERS for m in markers]
kept_markers = [m for m in markers if m not in REMOVE_MARKERS]
prot_arr = prot_arr[:, keep_mask]              # (889838, 175)
print(f"  After removing 17 markers: {prot_arr.shape}", flush=True)

# valley = 0: z > 0 → +1, z ≤ 0 → -1
prot_labels = np.where(prot_arr > 0, np.int8(1), np.int8(-1))  # (889838, 175)
print(f"  Labels: {(prot_labels == 1).sum()} positive, {(prot_labels == -1).sum()} negative entries", flush=True)

# generate cell_ids from row position (1-indexed, 6-digit zero-padded)
n_cells = prot_arr.shape[0]
cell_ids = [f"cell_{i+1:06d}" for i in range(n_cells)]

# load metadata for output
print("  Loading metadata...", flush=True)
meta = pd.read_csv(META_F, usecols=["batch", "patient", "cell_type_detailed", "status"],
                   dtype={"patient": str})
meta.insert(0, "cell_id", cell_ids)

# build protein label DataFrame
prot_cols = {f"prot_{m}": prot_labels[:, j] for j, m in enumerate(kept_markers)}
prot_df = pd.DataFrame({"cell_id": cell_ids, **prot_cols})
print(f"  Protein label DataFrame: {prot_df.shape}", flush=True)

# save protein marker list
with open(os.path.join(OUT_DIR, "protein_markers.txt"), "w") as f:
    f.write("\n".join(kept_markers) + "\n")
print("  Saved protein_markers.txt", flush=True)

# ── Step 2: build HVG union ────────────────────────────────────────────────────
print("\nStep 2: building HVG union gene list...", flush=True)

hvg_union = set()
for ct in ["CD4T", "CD8T", "Monocytes", "Bcells", "AllT"]:
    fpath = os.path.join(HVG_DIR, f"hvg_genes_{ct}.txt")
    genes = open(fpath).read().strip().split("\n")
    hvg_union.update(genes)
    print(f"  {ct}: {len(genes)} genes", flush=True)

hvg_genes = sorted(hvg_union)
print(f"  Union: {len(hvg_genes)} unique genes", flush=True)

with open(os.path.join(OUT_DIR, "rna_genes.txt"), "w") as f:
    f.write("\n".join(hvg_genes) + "\n")
print("  Saved rna_genes.txt", flush=True)

# ── Step 3: load RNA expression (one parquet at a time) ───────────────────────
print("\nStep 3: loading RNA expression files...", flush=True)

rna_files = sorted(glob.glob(os.path.join(RNA_DIR, "*.parquet")))
print(f"  Found {len(rna_files)} RNA parquet files", flush=True)

rna_chunks = []
for i, fpath in enumerate(rna_files):
    # read only cell_id + HVG union columns (subset to avoid loading 25990 cols)
    try:
        schema = pq.read_schema(fpath)
        available_cols = set(schema.names)
        load_cols = ["cell_id"] + [g for g in hvg_genes if g in available_cols]
        missing = [g for g in hvg_genes if g not in available_cols]
        chunk = pq.read_table(fpath, columns=load_cols).to_pandas()
        # fill missing genes with 0 before casting
        for g in missing:
            chunk[g] = np.float32(0.0)
        chunk = chunk[["cell_id"] + hvg_genes]
        # cast gene columns to float32 now — catches files with embedded error strings
        gene_cols = [g for g in hvg_genes]
        chunk[gene_cols] = chunk[gene_cols].astype(np.float32)
    except Exception as e:
        print(f"  WARNING: skipping bad file {os.path.basename(fpath)}: {e}", flush=True)
        continue

    rna_chunks.append(chunk)

    if (i + 1) % 50 == 0 or (i + 1) == len(rna_files):
        print(f"  Loaded {i+1}/{len(rna_files)} files, {sum(len(c) for c in rna_chunks)} cells so far", flush=True)

print("  Concatenating RNA chunks...", flush=True)
rna_df = pd.concat(rna_chunks, ignore_index=True)
del rna_chunks
print(f"  RNA DataFrame: {rna_df.shape}", flush=True)

# rename RNA columns with prefix
rna_df.columns = ["cell_id"] + [f"rna_{g}" for g in hvg_genes]

# ── Step 4: join protein + RNA on cell_id ─────────────────────────────────────
print("\nStep 4: joining protein labels and RNA...", flush=True)

combined = prot_df.merge(rna_df, on="cell_id", how="inner")
print(f"  Combined shape: {combined.shape}", flush=True)
print(f"  Cells with both protein + RNA: {len(combined)}", flush=True)

# align metadata to matched cells
meta_out = meta[meta["cell_id"].isin(combined["cell_id"])].reset_index(drop=True)
meta_out = combined[["cell_id"]].merge(meta_out, on="cell_id", how="left")

# ── Step 5: save ──────────────────────────────────────────────────────────────
print("\nStep 5: saving outputs...", flush=True)

combined.to_parquet(os.path.join(OUT_DIR, "combined.parquet"), index=False)
print(f"  Saved combined.parquet  ({combined.shape[0]} rows × {combined.shape[1]} cols)", flush=True)

meta_out.to_parquet(os.path.join(OUT_DIR, "metadata.parquet"), index=False)
print(f"  Saved metadata.parquet  ({meta_out.shape[0]} rows)", flush=True)

# ── Verification ───────────────────────────────────────────────────────────────
print("\n=== Verification ===", flush=True)
df = pd.read_parquet(os.path.join(OUT_DIR, "combined.parquet"))
prot_c = [c for c in df.columns if c.startswith("prot_")]
rna_c  = [c for c in df.columns if c.startswith("rna_")]
print(f"  Rows:            {len(df)}  (expected ~887,079)")
print(f"  Protein columns: {len(prot_c)}  (expected 175)")
print(f"  RNA columns:     {len(rna_c)}")
prot_vals = df[prot_c].values
print(f"  Protein unique values: {np.unique(prot_vals)}  (expected [-1  1])")
print(f"  Duplicate cell_ids:    {df['cell_id'].duplicated().sum()}")
print(f"  RNA min: {df[rna_c].values.min():.4f}  max: {df[rna_c].values.max():.4f}")
print("Done.", flush=True)
