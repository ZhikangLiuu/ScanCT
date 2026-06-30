"""
Prepare tree_input.csv + tree_input.dsc for within_g1 and between analyses
using binary protein labels (-1/+1) from 04_process_protein + RNA HVG expression.

Replicates 03_combined_data_trees/01_prepare_data.R but with binary protein features.

Run (from covid_data_fromtian/):
  LD_PRELOAD=/path/to/conda/pkgs/libstdcxx-14.2.0-hc0a3c3a_1/lib/libstdc++.so.6 \
  /path/to/conda/envs/py_env/bin/python3 \
  05_new_protein_label_trees/01_prepare_data.py
"""

import os
import numpy as np
import pandas as pd

ROOT    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE    = os.path.join(ROOT, "05_new_protein_label_trees")
HVG_DIR = os.path.join(ROOT, "03_combined_data_trees")

# ── cell type definitions ──────────────────────────────────────────────────────
CELL_TYPES = {
    "CD4T":      ["CD4+ T-cells"],
    "CD8T":      ["CD8+ T-cells"],
    "Monocytes": ["Monocytes"],
    "Bcells":    ["B-cells"],
    "AllT":      ["CD4+ T-cells", "CD8+ T-cells", "Other T-cells"],
}

# ── Step 1: load combined data + metadata ──────────────────────────────────────
print("Loading combined.parquet...", flush=True)
combined = pd.read_parquet(os.path.join(ROOT, "04_process_protein/data_result/combined.parquet"))
print(f"  Shape: {combined.shape}", flush=True)

prot_cols = [c for c in combined.columns if c.startswith("prot_")]
rna_cols  = [c for c in combined.columns if c.startswith("rna_")]
print(f"  Protein cols: {len(prot_cols)}, RNA cols: {len(rna_cols)}", flush=True)

print("Loading cell metadata...", flush=True)
n_all = 889838
cell_ids_all = [f"cell_{i+1:06d}" for i in range(n_all)]
meta = pd.read_csv(
    os.path.join(ROOT, "data/raw_data/cell_metadata_combined.csv"),
    usecols=["sample", "patient", "cell_type_detailed"],
    dtype={"patient": str},
)
meta["cell_id"] = cell_ids_all
# derive tp_num from sample: "1-2" → 2; non-integer samples (healthy controls) → NaN
meta["tp_num"] = pd.to_numeric(meta["sample"].str.split("-").str[-1], errors="coerce")
# parse patient to int where possible
meta["patient_int"] = pd.to_numeric(meta["patient"], errors="coerce")

# join combined with metadata on cell_id
df = combined.merge(meta[["cell_id", "patient_int", "cell_type_detailed", "tp_num"]],
                    on="cell_id", how="left")
print(f"  After join: {df.shape}", flush=True)

# ── Step 2: load G1/G2 patient IDs ────────────────────────────────────────────
g1_ids = set(pd.read_csv(os.path.join(ROOT, "01_Moderate_recover_rate/g1_patients.csv"))["patient"].tolist())
g2_ids = set(pd.read_csv(os.path.join(ROOT, "01_Moderate_recover_rate/g2_patients.csv"))["patient"].tolist())
print(f"G1 patients: {len(g1_ids)}, G2 patients: {len(g2_ids)}", flush=True)

# filter to G1+G2 patients, valid tp_num, exclude Bad-cells
g1g2_ids = g1_ids | g2_ids
df = df[
    df["patient_int"].isin(g1g2_ids) &
    df["tp_num"].notna() &
    (df["cell_type_detailed"] != "Bad-cells")
].copy()
df["patient_int"] = df["patient_int"].astype(int)
df["tp_num"]      = df["tp_num"].astype(int)
print(f"After G1+G2 filter: {len(df)} cells", flush=True)


# ── helper: write DSC file ─────────────────────────────────────────────────────
def write_dsc(path, feature_cols):
    lines = ['"tree_input.csv"', "NA", "2"]
    lines.append(f'1 "Y" "d"')
    for i, col in enumerate(feature_cols, start=2):
        lines.append(f'{i} "{col}" "s"')
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


# ── helper: compute deltas and save ───────────────────────────────────────────
def compute_and_save(cells, ref_tp, y_label, prot_features, rna_features, out_dir):
    """
    cells      : DataFrame of cells to label (already filtered by cell type)
    ref_tp     : dict {patient_int: {col: mean_value}} for reference timepoint
    y_label    : string label for Y column
    """
    feat_cols = prot_features + rna_features
    ref_df = pd.DataFrame(ref_tp).T   # patients × features
    ref_df.index.name = "patient_int"
    ref_df = ref_df.reset_index()

    merged = cells[["patient_int"] + feat_cols].merge(ref_df, on="patient_int", suffixes=("", "_ref"))

    delta = pd.DataFrame(index=merged.index)
    for col in feat_cols:
        delta[col] = merged[col].values - merged[col + "_ref"].values

    # drop zero-variance RNA columns
    rna_feat_set = set(rna_features)
    keep_rna = [c for c in rna_features if delta[c].std() > 0]
    dropped = len(rna_features) - len(keep_rna)
    if dropped:
        print(f"    Dropped {dropped} zero-variance RNA columns", flush=True)

    out_cols = prot_features + keep_rna
    out = delta[out_cols].copy()
    out.insert(0, "Y", y_label)
    return out


def save_tree_input(data, out_dir):
    feat_cols = [c for c in data.columns if c != "Y"]
    csv_path = os.path.join(out_dir, "tree_input.csv")
    dsc_path = os.path.join(out_dir, "tree_input.dsc")
    data.to_csv(csv_path, index=False)
    write_dsc(dsc_path, feat_cols)
    print(f"    Saved {len(data)} rows × {len(feat_cols)} features → {os.path.relpath(out_dir, ROOT)}", flush=True)


# ── Step 3: process each cell type ────────────────────────────────────────────
for ct_name, ct_labels in CELL_TYPES.items():
    print(f"\n{'='*60}", flush=True)
    print(f"Cell type: {ct_name}", flush=True)

    # load cell-type HVG list
    hvg_genes = open(os.path.join(HVG_DIR, f"hvg_genes_{ct_name}.txt")).read().strip().split("\n")
    rna_features = [f"rna_{g}" for g in hvg_genes if f"rna_{g}" in set(rna_cols)]
    prot_features = prot_cols[:]
    print(f"  HVG genes: {len(rna_features)}", flush=True)

    feat_cols = prot_features + rna_features
    ct_df = df[df["cell_type_detailed"].isin(ct_labels)].copy()
    print(f"  G1+G2 cells in this type: {len(ct_df)}", flush=True)

    # ── within_g1 ─────────────────────────────────────────────────────────────
    print(f"  within_g1:", flush=True)
    g1_df = ct_df[ct_df["patient_int"].isin(g1_ids)].copy()

    # reference means
    ref1_g1 = g1_df[g1_df["tp_num"] == 1].groupby("patient_int")[feat_cols].mean().to_dict("index")
    ref2_g1 = g1_df[g1_df["tp_num"] == 2].groupby("patient_int")[feat_cols].mean().to_dict("index")

    # T2 cells (stable): delta vs T1
    t2_g1 = g1_df[g1_df["tp_num"] == 2]
    t2_g1 = t2_g1[t2_g1["patient_int"].isin(ref1_g1)]
    print(f"    T2 (stable): {len(t2_g1)} cells", flush=True)
    stable_df = compute_and_save(t2_g1, ref1_g1, "stable", prot_features, rna_features,
                                  os.path.join(BASE, f"within_g1/{ct_name}"))

    # T3 cells (recovery): delta vs T2
    t3_g1 = g1_df[g1_df["tp_num"] == 3]
    t3_g1 = t3_g1[t3_g1["patient_int"].isin(ref2_g1)]
    print(f"    T3 (recovery): {len(t3_g1)} cells", flush=True)
    recovery_df = compute_and_save(t3_g1, ref2_g1, "recovery", prot_features, rna_features,
                                    os.path.join(BASE, f"within_g1/{ct_name}"))

    # align RNA columns (zero-variance filter may differ between T2/T3 runs)
    rna_stable   = set(c for c in stable_df.columns if c.startswith("rna_"))
    rna_recovery = set(c for c in recovery_df.columns if c.startswith("rna_"))
    common_rna   = rna_stable & rna_recovery
    final_rna    = [c for c in rna_features if c in common_rna]
    final_prot   = [c for c in stable_df.columns if c.startswith("prot_")]

    within_data = pd.concat([
        stable_df[["Y"] + final_prot + final_rna],
        recovery_df[["Y"] + final_prot + final_rna],
    ], ignore_index=True)
    save_tree_input(within_data, os.path.join(BASE, f"within_g1/{ct_name}"))

    # ── between ───────────────────────────────────────────────────────────────
    print(f"  between:", flush=True)
    ref1_all = ct_df[ct_df["tp_num"] == 1].groupby("patient_int")[feat_cols].mean().to_dict("index")

    t2_all = ct_df[ct_df["tp_num"] == 2]
    t2_all = t2_all[t2_all["patient_int"].isin(ref1_all)].copy()
    t2_all["Y_label"] = t2_all["patient_int"].apply(lambda p: "G1" if p in g1_ids else "G2")
    print(f"    T2 G1: {(t2_all['Y_label']=='G1').sum()}, T2 G2: {(t2_all['Y_label']=='G2').sum()}", flush=True)

    between_df = compute_and_save(t2_all, ref1_all, None, prot_features, rna_features,
                                   os.path.join(BASE, f"between/{ct_name}"))
    between_df["Y"] = t2_all["Y_label"].values
    between_rna  = [c for c in between_df.columns if c.startswith("rna_")]
    between_prot = [c for c in between_df.columns if c.startswith("prot_")]
    between_data = between_df[["Y"] + between_prot + between_rna]
    save_tree_input(between_data, os.path.join(BASE, f"between/{ct_name}"))

print("\nAll tree inputs prepared.", flush=True)
