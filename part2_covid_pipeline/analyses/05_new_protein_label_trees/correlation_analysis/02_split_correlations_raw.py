#!/path/to/conda/envs/py_env/bin/python3
"""
RAW (pre-delta) version of the split-variable correlation analysis.

Companion to 01_split_correlations.py. Same logic and outputs, but correlations are computed
on the ORIGINAL pre-delta values from 04_process_protein/data_result/combined.parquet
(protein = raw +/-1, RNA = raw log-expression) instead of the delta features in tree_input.csv.

Why: on the delta features Pearson collapses to ~0 because RNA is ~75% exact zeros (the
zero mass kills linear covariation). Raw values give more interpretable co-expression
correlations. NOTE: raw RNA is still ~75% zeros, so RNA-RNA Pearson stays modest -> Spearman
remains the metric to trust; raw mainly improves interpretability and the protein side.

Cell mapping: tree_input.csv (delta) has no cell_id but nod_infor.txt is row-aligned to it.
We reconstruct the exact cell order 13's prep produced (deterministic filters), then verify by
recomputing the delta for the split variables from raw and comparing to tree_input.csv.

Outputs (alongside the delta version, suffixed _raw):
  results/{analysis}/{ct}/top30_correlations_raw.csv, protein_ranked_raw.csv
  results/summary_best_protein_per_split_raw.csv, summary_protein_hits_raw.csv

Run (from covid_data_fromtian/):
  /path/to/conda/envs/py_env/bin/python3 \
  05_new_protein_label_trees/correlation_analysis/02_split_correlations_raw.py
"""

import os
import re
import numpy as np
import pandas as pd

HERE     = os.path.dirname(os.path.abspath(__file__))
TREE_SRC = os.path.dirname(HERE)                                   # 05_new_protein_label_trees/
ROOT     = os.path.dirname(TREE_SRC)                               # covid_data_fromtian/
OUT_ROOT = os.path.join(HERE, "results")
HVG_DIR  = os.path.join(ROOT, "03_combined_data_trees")
TOP_N    = 30

CELL_TYPES = {
    "CD4T": ["CD4+ T-cells"], "CD8T": ["CD8+ T-cells"], "Monocytes": ["Monocytes"],
    "Bcells": ["B-cells"], "AllT": ["CD4+ T-cells", "CD8+ T-cells", "Other T-cells"],
}
ANALYSES = ["within_g1", "between"]
SPLIT_RE = re.compile(r"^\s*Node\s+(\d+):\s+(\S+)\s+<=\s+(\S+)\s*$")


# ── tree-structure / node helpers (shared with 01) ─────────────────────────────
def parse_split_nodes(output_path):
    nodes, seen, in_struct = [], set(), False
    for line in open(output_path):
        if "Structure of final tree" in line:
            in_struct = True; continue
        if in_struct:
            if line.strip() == "" and nodes:
                break
            m = SPLIT_RE.match(line)
            if m and int(m.group(1)) not in seen:
                seen.add(int(m.group(1)))
                nodes.append({"node_id": int(m.group(1)), "split_var": m.group(2),
                              "threshold": float(m.group(3))})
    return nodes


def ancestors(term):
    out, t = set(), int(term)
    while t >= 1:
        out.add(t); t //= 2
    return out


def node_masks(term_arr, node_id):
    uniq = np.unique(term_arr)
    at   = [t for t in uniq if node_id in ancestors(t)]
    left = [t for t in at if (2 * node_id) in ancestors(t)]
    return np.isin(term_arr, at), np.isin(term_arr, left)


def corr_one_vs_many(x, M):
    x = np.asarray(x, float); M = np.asarray(M, float)
    xc = x - x.mean(); xs = np.sqrt((xc * xc).sum())
    Mc = M - M.mean(axis=0, keepdims=True); Ms = np.sqrt((Mc * Mc).sum(axis=0))
    denom = xs * Ms
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(denom > 0, (xc @ Mc) / denom, np.nan)


# ── load raw combined + metadata once, filter to G1+G2 non-Bad ─────────────────
print("Loading combined.parquet (raw) ...", flush=True)
combined = pd.read_parquet(os.path.join(ROOT, "04_process_protein/data_result/combined.parquet"))
prot_cols = [c for c in combined.columns if c.startswith("prot_")]
rna_cols  = [c for c in combined.columns if c.startswith("rna_")]
combined[rna_cols] = combined[rna_cols].astype("float32")          # shrink memory

n_all = 889838
meta = pd.read_csv(os.path.join(ROOT, "data/raw_data/cell_metadata_combined.csv"),
                   usecols=["sample", "patient", "cell_type_detailed"], dtype={"patient": str})
meta["cell_id"]     = [f"cell_{i+1:06d}" for i in range(n_all)]
meta["tp_num"]      = pd.to_numeric(meta["sample"].str.split("-").str[-1], errors="coerce")
meta["patient_int"] = pd.to_numeric(meta["patient"], errors="coerce")

df = combined.merge(meta[["cell_id", "patient_int", "cell_type_detailed", "tp_num"]],
                    on="cell_id", how="left")
del combined

g1_ids = set(pd.read_csv(os.path.join(ROOT, "01_Moderate_recover_rate/g1_patients.csv"))["patient"])
g2_ids = set(pd.read_csv(os.path.join(ROOT, "01_Moderate_recover_rate/g2_patients.csv"))["patient"])
df = df[df["patient_int"].isin(g1_ids | g2_ids) & df["tp_num"].notna()
        & (df["cell_type_detailed"] != "Bad-cells")].copy()
df["patient_int"] = df["patient_int"].astype(int)
df["tp_num"]      = df["tp_num"].astype(int)
print(f"  G1+G2 non-Bad cells: {len(df)}", flush=True)


def reconstruct_order(ct_df, analysis):
    """Cell IDs in the exact row order 13's prep wrote to tree_input.csv, plus the
    per-row reference timepoint (1 or 2) needed to recompute the delta for verification."""
    g1_df = ct_df[ct_df["patient_int"].isin(g1_ids)]
    if analysis == "within_g1":
        pat_T1 = set(g1_df[g1_df["tp_num"] == 1]["patient_int"].unique())
        pat_T2 = set(g1_df[g1_df["tp_num"] == 2]["patient_int"].unique())
        t2 = g1_df[(g1_df["tp_num"] == 2) & g1_df["patient_int"].isin(pat_T1)]   # stable, ref=T1
        t3 = g1_df[(g1_df["tp_num"] == 3) & g1_df["patient_int"].isin(pat_T2)]   # recovery, ref=T2
        cells = pd.concat([t2, t3])
        ref_tp = np.r_[np.full(len(t2), 1), np.full(len(t3), 2)]
    else:  # between
        pat_T1 = set(ct_df[ct_df["tp_num"] == 1]["patient_int"].unique())
        cells = ct_df[(ct_df["tp_num"] == 2) & ct_df["patient_int"].isin(pat_T1)]  # ref=T1
        ref_tp = np.full(len(cells), 1)
    return cells, ref_tp


def verify_alignment(ct_df, analysis, cells, ref_tp, split_vars, src):
    """Recompute delta for split vars from raw and compare to tree_input.csv columns."""
    uniq = list(dict.fromkeys(split_vars))             # de-dup, preserve order
    g1_df = ct_df[ct_df["patient_int"].isin(g1_ids)]
    ref1_src = g1_df if analysis == "within_g1" else ct_df
    ref1 = ref1_src[ref1_src["tp_num"] == 1].groupby("patient_int")[uniq].mean()
    ref2 = g1_df[g1_df["tp_num"] == 2].groupby("patient_int")[uniq].mean()
    pat = cells["patient_int"].to_numpy()
    raw_sv = cells[uniq].to_numpy(float)
    refmat = np.where(ref_tp[:, None] == 1,
                      ref1.reindex(pat).to_numpy(), ref2.reindex(pat).to_numpy())
    recomputed = raw_sv - refmat
    truth = pd.read_csv(os.path.join(src, "tree_input.csv"), usecols=uniq)[uniq].to_numpy()
    if truth.shape[0] != recomputed.shape[0]:
        return f"ROW COUNT MISMATCH ({truth.shape[0]} vs {recomputed.shape[0]})"
    return float(np.nanmax(np.abs(recomputed - truth)))


def process(analysis, ct, ct_labels, best_rows):
    src = os.path.join(TREE_SRC, analysis, ct)
    out = os.path.join(OUT_ROOT, analysis, ct); os.makedirs(out, exist_ok=True)
    if not all(os.path.exists(os.path.join(src, f)) for f in ("output.txt", "tree_input.csv", "nod_infor.txt")):
        print(f"  SKIP {analysis}/{ct}"); return
    split_nodes = parse_split_nodes(os.path.join(src, "output.txt"))
    if not split_nodes:
        print(f"  {analysis}/{ct}: no splits"); return

    feat_cols = [c for c in pd.read_csv(os.path.join(src, "tree_input.csv"), nrows=0).columns if c != "Y"]
    ct_df = df[df["cell_type_detailed"].isin(ct_labels)]
    cells, ref_tp = reconstruct_order(ct_df, analysis)

    term = pd.read_csv(os.path.join(src, "nod_infor.txt"), sep=r"\s+")["node"].to_numpy()
    if len(term) != len(cells):
        print(f"  WARN {analysis}/{ct}: reconstructed {len(cells)} != nod_infor {len(term)}; SKIP"); return

    split_vars = [n["split_var"] for n in split_nodes if n["split_var"] in feat_cols]
    diff = verify_alignment(ct_df, analysis, cells, ref_tp, split_vars, src)
    print(f"  {analysis}/{ct}: cells={len(cells)} | align-check max|delta_recomp-truth| = {diff}", flush=True)

    # raw feature matrix in tree-row order
    Mraw    = cells[feat_cols].to_numpy(float)
    var_arr = np.array(feat_cols)
    is_prot = np.char.startswith(var_arr.astype(str), "prot_")
    col_idx = {c: i for i, c in enumerate(feat_cols)}

    top_rows, prot_rows = [], []
    for nd in split_nodes:
        sv, nid = nd["split_var"], nd["node_id"]
        reach, goleft = node_masks(term, nid)
        n_cells = int(reach.sum())
        if sv not in col_idx or n_cells < 20:
            continue
        sub = Mraw[reach]; svi = col_idx[sv]
        sub_rank = pd.DataFrame(sub).rank().to_numpy()
        r_p = corr_one_vs_many(sub[:, svi], sub)
        r_s = corr_one_vs_many(sub_rank[:, svi], sub_rank)
        r_part = corr_one_vs_many(goleft[reach].astype(float), sub)
        stype = "prot" if sv.startswith("prot_") else "rna"

        absr = np.where(np.isfinite(r_s), np.abs(r_s), -1.0)
        order_all = [j for j in np.argsort(-absr) if j != svi and np.isfinite(r_s[j])]
        rank_of = {j: i + 1 for i, j in enumerate(order_all)}

        def rec(j, rank):
            return {"node_id": nid, "split_var": sv, "split_type": stype, "n_cells": n_cells,
                    "rank_among_all": rank, "variable": feat_cols[j],
                    "var_type": "prot" if is_prot[j] else "rna", "is_protein": bool(is_prot[j]),
                    "pearson_vs_split": round(float(r_p[j]), 4) if np.isfinite(r_p[j]) else np.nan,
                    "spearman_vs_split": round(float(r_s[j]), 4) if np.isfinite(r_s[j]) else np.nan,
                    "r_partition": round(float(r_part[j]), 4) if np.isfinite(r_part[j]) else np.nan}

        for rank, j in enumerate(order_all[:TOP_N], 1):
            top_rows.append(rec(j, rank))
        prot_order = [j for j in order_all if is_prot[j]]
        for j in prot_order:
            r = rec(j, rank_of[j]); r["in_top30"] = rank_of[j] <= TOP_N
            prot_rows.append(r)
        if prot_order:
            jb = prot_order[0]
            best_rows.append({"analysis": analysis, "cell_type": ct, "node_id": nid,
                              "split_var": sv, "split_type": stype, "n_cells": n_cells,
                              "best_protein": feat_cols[jb], "best_protein_rank_among_all": rank_of[jb],
                              "spearman_vs_split": round(float(r_s[jb]), 4),
                              "pearson_vs_split": round(float(r_p[jb]), 4),
                              "n_protein_in_top30": int(sum(rank_of[j] <= TOP_N for j in prot_order))})

    pd.DataFrame(top_rows).to_csv(os.path.join(out, "top30_correlations_raw.csv"), index=False)
    pd.DataFrame(prot_rows).to_csv(os.path.join(out, "protein_ranked_raw.csv"), index=False)


def main():
    best_rows = []
    for analysis in ANALYSES:
        for ct, labels in CELL_TYPES.items():
            process(analysis, ct, labels, best_rows)
    bdf = pd.DataFrame(best_rows)
    bdf.to_csv(os.path.join(OUT_ROOT, "summary_best_protein_per_split_raw.csv"), index=False)
    if not bdf.empty:
        roll = (bdf.assign(abss=bdf["spearman_vs_split"].abs())
                   .groupby("best_protein")
                   .agg(n_splits_as_best=("best_protein", "size"),
                        min_rank_among_all=("best_protein_rank_among_all", "min"),
                        max_abs_spearman=("abss", "max"), n_trees=("cell_type", "nunique"))
                   .sort_values(["n_splits_as_best", "max_abs_spearman"], ascending=False).reset_index())
        roll.to_csv(os.path.join(OUT_ROOT, "summary_protein_hits_raw.csv"), index=False)
        rb = bdf[bdf["split_type"] == "rna"]
        print(f"\n[RAW] RNA splits: best-protein |spearman| median {rb['spearman_vs_split'].abs().median():.2f} "
              f"(max {rb['spearman_vs_split'].abs().max():.2f}); "
              f"|pearson| median {rb['pearson_vs_split'].abs().median():.2f}; "
              f"best-protein rank-among-all median {int(rb['best_protein_rank_among_all'].median())}.")
    print("Done.")


if __name__ == "__main__":
    main()
