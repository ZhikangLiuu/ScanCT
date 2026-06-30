#!/path/to/conda/envs/py_env/bin/python3
"""
WITHIN-PATIENT correlation — the patient-confound-free arbiter.

Companion to 01 (delta) and 02 (raw). Same per-split structure, but every variable is first
**centered within each patient** (subtract that patient's mean among the cells reaching the
node), then the centered values are pooled and correlated. This removes between-patient
differences, leaving only cell-to-cell co-variation inside patients — i.e. it controls for
patient identity (equivalent to a partial correlation with patient as a categorical).

Why this is the arbiter: within a patient, delta = raw - (a per-patient constant), and
correlation is invariant to subtracting a constant, so within-patient correlation is IDENTICAL
whether computed on raw or delta. The big raw-vs-delta gap therefore lives entirely in the
between-patient component; this script strips that out. If a delta correlation collapses here,
it was a patient-structure artifact.

Computed on the raw values from 04_process_protein/data_result/combined.parquet (raw == delta
for this purpose). Cell order reconstructed exactly as 13's prep and verified against
tree_input.csv (same self-check as 02).

Outputs (suffix _wp):
  results/{analysis}/{ct}/top30_correlations_wp.csv, protein_ranked_wp.csv
  results/summary_best_protein_per_split_wp.csv, summary_protein_hits_wp.csv

Extra columns: n_patients (in node), n_eff_patients (patients with >=2 cells -> the ones that
actually contribute after centering).

Run (from covid_data_fromtian/):
  LD_PRELOAD=/path/to/conda/pkgs/libstdcxx-14.2.0-hc0a3c3a_1/lib/libstdc++.so.6 \
  /path/to 05_new_protein_label_trees/correlation_analysis/03_within_patient_correlations.py
"""

import os
import re
import numpy as np
import pandas as pd

HERE     = os.path.dirname(os.path.abspath(__file__))
TREE_SRC = os.path.dirname(HERE)
ROOT     = os.path.dirname(TREE_SRC)
OUT_ROOT = os.path.join(HERE, "results")
TOP_N    = 30

CELL_TYPES = {
    "CD4T": ["CD4+ T-cells"], "CD8T": ["CD8+ T-cells"], "Monocytes": ["Monocytes"],
    "Bcells": ["B-cells"], "AllT": ["CD4+ T-cells", "CD8+ T-cells", "Other T-cells"],
}
ANALYSES = ["within_g1", "between"]
SPLIT_RE = re.compile(r"^\s*Node\s+(\d+):\s+(\S+)\s+<=\s+(\S+)\s*$")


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


def center_within_patient(M, codes, n_groups):
    """Subtract each patient's column-means; returns centered matrix and per-group counts."""
    sums = np.zeros((n_groups, M.shape[1]))
    np.add.at(sums, codes, M)
    counts = np.bincount(codes, minlength=n_groups).astype(float)
    means = sums / counts[:, None]
    return M - means[codes], counts


# ── load raw combined + metadata once, filter to G1+G2 non-Bad (same as 02) ────
print("Loading combined.parquet (raw) ...", flush=True)
combined = pd.read_parquet(os.path.join(ROOT, "04_process_protein/data_result/combined.parquet"))
rna_cols = [c for c in combined.columns if c.startswith("rna_")]
combined[rna_cols] = combined[rna_cols].astype("float32")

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
    g1_df = ct_df[ct_df["patient_int"].isin(g1_ids)]
    if analysis == "within_g1":
        pat_T1 = set(g1_df[g1_df["tp_num"] == 1]["patient_int"].unique())
        pat_T2 = set(g1_df[g1_df["tp_num"] == 2]["patient_int"].unique())
        t2 = g1_df[(g1_df["tp_num"] == 2) & g1_df["patient_int"].isin(pat_T1)]
        t3 = g1_df[(g1_df["tp_num"] == 3) & g1_df["patient_int"].isin(pat_T2)]
        cells = pd.concat([t2, t3]); ref_tp = np.r_[np.full(len(t2), 1), np.full(len(t3), 2)]
    else:
        pat_T1 = set(ct_df[ct_df["tp_num"] == 1]["patient_int"].unique())
        cells = ct_df[(ct_df["tp_num"] == 2) & ct_df["patient_int"].isin(pat_T1)]
        ref_tp = np.full(len(cells), 1)
    return cells, ref_tp


def verify_alignment(ct_df, analysis, cells, ref_tp, split_vars, src):
    uniq = list(dict.fromkeys(split_vars))
    g1_df = ct_df[ct_df["patient_int"].isin(g1_ids)]
    ref1_src = g1_df if analysis == "within_g1" else ct_df
    ref1 = ref1_src[ref1_src["tp_num"] == 1].groupby("patient_int")[uniq].mean()
    ref2 = g1_df[g1_df["tp_num"] == 2].groupby("patient_int")[uniq].mean()
    pat = cells["patient_int"].to_numpy()
    refmat = np.where(ref_tp[:, None] == 1, ref1.reindex(pat).to_numpy(), ref2.reindex(pat).to_numpy())
    recomputed = cells[uniq].to_numpy(float) - refmat
    truth = pd.read_csv(os.path.join(src, "tree_input.csv"), usecols=uniq)[uniq].to_numpy()
    if truth.shape[0] != recomputed.shape[0]:
        return f"ROW MISMATCH ({truth.shape[0]} vs {recomputed.shape[0]})"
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
    print(f"  {analysis}/{ct}: cells={len(cells)} | align-check={diff:.1e}", flush=True)

    Mraw    = cells[feat_cols].to_numpy(float)
    pat_arr = cells["patient_int"].to_numpy()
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
        sub = Mraw[reach]
        codes, uniq = pd.factorize(pat_arr[reach])
        Mc, counts = center_within_patient(sub, codes, len(uniq))
        n_patients = len(uniq); n_eff = int((counts >= 2).sum())

        svi = col_idx[sv]
        gL = goleft[reach].astype(float)
        gL_c, _ = center_within_patient(gL[:, None], codes, len(uniq)); gL_c = gL_c[:, 0]
        Mc_rank = pd.DataFrame(Mc).rank().to_numpy()
        r_p = corr_one_vs_many(Mc[:, svi], Mc)
        r_s = corr_one_vs_many(Mc_rank[:, svi], Mc_rank)
        r_part = corr_one_vs_many(gL_c, Mc)
        stype = "prot" if sv.startswith("prot_") else "rna"

        absr = np.where(np.isfinite(r_s), np.abs(r_s), -1.0)
        order_all = [j for j in np.argsort(-absr) if j != svi and np.isfinite(r_s[j])]
        rank_of = {j: i + 1 for i, j in enumerate(order_all)}

        def rec(j, rank):
            return {"node_id": nid, "split_var": sv, "split_type": stype, "n_cells": n_cells,
                    "n_patients": n_patients, "n_eff_patients": n_eff, "rank_among_all": rank,
                    "variable": feat_cols[j], "var_type": "prot" if is_prot[j] else "rna",
                    "is_protein": bool(is_prot[j]),
                    "pearson_within": round(float(r_p[j]), 4) if np.isfinite(r_p[j]) else np.nan,
                    "spearman_within": round(float(r_s[j]), 4) if np.isfinite(r_s[j]) else np.nan,
                    "r_partition_within": round(float(r_part[j]), 4) if np.isfinite(r_part[j]) else np.nan}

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
                              "n_eff_patients": n_eff, "best_protein": feat_cols[jb],
                              "best_protein_rank_among_all": rank_of[jb],
                              "spearman_within": round(float(r_s[jb]), 4),
                              "pearson_within": round(float(r_p[jb]), 4),
                              "n_protein_in_top30": int(sum(rank_of[j] <= TOP_N for j in prot_order))})

    pd.DataFrame(top_rows).to_csv(os.path.join(out, "top30_correlations_wp.csv"), index=False)
    pd.DataFrame(prot_rows).to_csv(os.path.join(out, "protein_ranked_wp.csv"), index=False)


def main():
    best_rows = []
    for analysis in ANALYSES:
        for ct, labels in CELL_TYPES.items():
            process(analysis, ct, labels, best_rows)
    bdf = pd.DataFrame(best_rows)
    bdf.to_csv(os.path.join(OUT_ROOT, "summary_best_protein_per_split_wp.csv"), index=False)
    if not bdf.empty:
        roll = (bdf.assign(abss=bdf["spearman_within"].abs())
                   .groupby("best_protein")
                   .agg(n_splits_as_best=("best_protein", "size"),
                        min_rank_among_all=("best_protein_rank_among_all", "min"),
                        max_abs_spearman=("abss", "max"), n_trees=("cell_type", "nunique"))
                   .sort_values(["n_splits_as_best", "max_abs_spearman"], ascending=False).reset_index())
        roll.to_csv(os.path.join(OUT_ROOT, "summary_protein_hits_wp.csv"), index=False)
        rb = bdf[bdf["split_type"] == "rna"]
        print(f"\n[WITHIN-PATIENT] RNA splits: best-protein |spearman| median "
              f"{rb['spearman_within'].abs().median():.2f} (max {rb['spearman_within'].abs().max():.2f}); "
              f"best-protein rank-among-all median {int(rb['best_protein_rank_among_all'].median())}.")
    print("Done.")


if __name__ == "__main__":
    main()
