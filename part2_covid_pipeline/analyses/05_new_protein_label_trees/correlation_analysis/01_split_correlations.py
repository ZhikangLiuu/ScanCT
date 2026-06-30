#!/path/to/conda/envs/py_env/bin/python3
"""
Split-variable -> all-other-variable correlation for the 05_new_protein_label_trees GUIDE trees.

For every SPLIT node, correlate its splitting variable against ALL other variables
(protein + RNA) on the cells that REACH that node, rank by |Spearman|, and emit:

  1. top30_correlations.csv : the top-30 variables overall (you can see which, if any, are protein)
  2. protein_ranked.csv     : EVERY protein for that split, with its rank AMONG ALL variables,
                              its Spearman/Pearson, and whether it made the top-30.

Why both: a fixed top-30 of an RNA split is dominated by other RNA genes (they share the
~29% co-zero structure -> inflated Spearman). A protein can be strongly correlated (e.g.
spearman ~ -0.6) yet sit at rank ~31 and vanish from a top-30 list. The protein_ranked
table shows the real correlation and rank, so "not in top-30" is never mis-read as
"uncorrelated".

Node membership is rebuilt from nod_infor.txt terminal IDs (GUIDE binary numbering: children
of n are 2n / 2n+1). ROOT (id=1) uses all cells, so its lists are the global correlation.

Reported per entry:
  pearson_vs_split  / spearman_vs_split : corr(split_var, variable)   [spearman = ranking key]
  r_partition       : corr(variable, goes_left). NOTE: splits are often very imbalanced, which
                      compresses point-biserial for ALL variables (RNA included) -> it does NOT
                      discriminate protein; kept for reference only, do not over-interpret.

Run (from covid_data_fromtian/):
  /path/to/conda/envs/py_env/bin/python3 \
  05_new_protein_label_trees/correlation_analysis/01_split_correlations.py
"""

import os
import re
import numpy as np
import pandas as pd

HERE     = os.path.dirname(os.path.abspath(__file__))
TREE_SRC = os.path.dirname(HERE)
OUT_ROOT = os.path.join(HERE, "results")
TOP_N    = 30

CELL_TYPES = ["CD4T", "CD8T", "Monocytes", "Bcells", "AllT"]
ANALYSES   = ["within_g1", "between"]
SPLIT_RE   = re.compile(r"^\s*Node\s+(\d+):\s+(\S+)\s+<=\s+(\S+)\s*$")


def parse_split_nodes(output_path):
    nodes, seen, in_struct = [], set(), False
    for line in open(output_path):
        if "Structure of final tree" in line:
            in_struct = True
            continue
        if in_struct:
            if line.strip() == "" and nodes:
                break
            m = SPLIT_RE.match(line)
            if m and int(m.group(1)) not in seen:
                seen.add(int(m.group(1)))
                nodes.append({"node_id": int(m.group(1)),
                              "split_var": m.group(2),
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


def process_tree(analysis, ct, best_rows):
    src = os.path.join(TREE_SRC, analysis, ct)
    out = os.path.join(OUT_ROOT, analysis, ct)
    os.makedirs(out, exist_ok=True)

    out_txt = os.path.join(src, "output.txt")
    csv     = os.path.join(src, "tree_input.csv")
    nodf    = os.path.join(src, "nod_infor.txt")
    if not all(os.path.exists(p) for p in (out_txt, csv, nodf)):
        print(f"  SKIP {analysis}/{ct}: missing files"); return

    split_nodes = parse_split_nodes(out_txt)
    if not split_nodes:
        print(f"  {analysis}/{ct}: no split nodes"); return

    print(f"  {analysis}/{ct}: loading data ({len(split_nodes)} split nodes)...", flush=True)
    var_cols = [c for c in pd.read_csv(csv, nrows=0).columns if c != "Y"]
    df = pd.read_csv(csv, usecols=var_cols, dtype={c: "float32" for c in var_cols})

    nod = pd.read_csv(nodf, sep=r"\s+")
    term_arr = nod["node"].to_numpy()
    if len(term_arr) != len(df):
        print(f"  WARN {analysis}/{ct}: row mismatch; skipping"); return

    var_arr = np.array(var_cols)
    is_prot = np.char.startswith(var_arr.astype(str), "prot_")
    Mfull   = df.to_numpy()
    col_idx = {c: i for i, c in enumerate(var_cols)}

    node_rows, top_rows, prot_rows = [], [], []
    for nd in split_nodes:
        sv, nid, thr = nd["split_var"], nd["node_id"], nd["threshold"]
        reach, goleft = node_masks(term_arr, nid)
        n_cells = int(reach.sum()); n_left = int(goleft.sum())
        stype = "prot" if sv.startswith("prot_") else "rna"
        node_rows.append({"node_id": nid, "split_var": sv, "split_type": stype,
                          "threshold": thr, "n_cells": n_cells,
                          "n_left": n_left, "n_right": n_cells - n_left})
        if sv not in col_idx or n_cells < 20:
            continue

        sub = Mfull[reach]
        svi = col_idx[sv]
        sub_rank = pd.DataFrame(sub).rank().to_numpy()
        r_p = corr_one_vs_many(sub[:, svi], sub)
        r_s = corr_one_vs_many(sub_rank[:, svi], sub_rank)
        r_part = corr_one_vs_many(goleft[reach].astype(float), sub)

        absr = np.where(np.isfinite(r_s), np.abs(r_s), -1.0)
        order_all = [j for j in np.argsort(-absr) if j != svi and np.isfinite(r_s[j])]
        rank_of = {j: i + 1 for i, j in enumerate(order_all)}

        def rec(j, rank):
            return {"node_id": nid, "split_var": sv, "split_type": stype, "n_cells": n_cells,
                    "rank_among_all": rank, "variable": var_cols[j],
                    "var_type": "prot" if is_prot[j] else "rna", "is_protein": bool(is_prot[j]),
                    "pearson_vs_split": round(float(r_p[j]), 4) if np.isfinite(r_p[j]) else np.nan,
                    "spearman_vs_split": round(float(r_s[j]), 4) if np.isfinite(r_s[j]) else np.nan,
                    "r_partition": round(float(r_part[j]), 4) if np.isfinite(r_part[j]) else np.nan}

        for rank, j in enumerate(order_all[:TOP_N], 1):
            top_rows.append(rec(j, rank))

        prot_in_order = [j for j in order_all if is_prot[j]]      # proteins, already rank-sorted
        for j in prot_in_order:
            r = rec(j, rank_of[j]); r["in_top30"] = rank_of[j] <= TOP_N
            prot_rows.append(r)

        if prot_in_order:
            jb = prot_in_order[0]
            best_rows.append({"analysis": analysis, "cell_type": ct, "node_id": nid,
                              "split_var": sv, "split_type": stype, "n_cells": n_cells,
                              "best_protein": var_cols[jb], "best_protein_rank_among_all": rank_of[jb],
                              "spearman_vs_split": round(float(r_s[jb]), 4),
                              "pearson_vs_split": round(float(r_p[jb]), 4),
                              "n_protein_in_top30": int(sum(rank_of[j] <= TOP_N for j in prot_in_order))})

    pd.DataFrame(node_rows).to_csv(os.path.join(out, "split_nodes.csv"), index=False)
    pd.DataFrame(top_rows).to_csv(os.path.join(out, "top30_correlations.csv"), index=False)
    pd.DataFrame(prot_rows).to_csv(os.path.join(out, "protein_ranked.csv"), index=False)
    print(f"    -> {len(split_nodes)} splits; top30 + protein_ranked written", flush=True)


def main():
    best_rows = []
    for analysis in ANALYSES:
        for ct in CELL_TYPES:
            process_tree(analysis, ct, best_rows)

    os.makedirs(OUT_ROOT, exist_ok=True)
    bdf = pd.DataFrame(best_rows)
    bdf.to_csv(os.path.join(OUT_ROOT, "summary_best_protein_per_split.csv"), index=False)

    if not bdf.empty:
        # roll-up: for each protein, how often it is the single best protein at a split, and
        # its strongest correlation / best rank-among-all achieved anywhere.
        roll = (bdf.assign(abss=bdf["spearman_vs_split"].abs())
                   .groupby("best_protein")
                   .agg(n_splits_as_best=("best_protein", "size"),
                        min_rank_among_all=("best_protein_rank_among_all", "min"),
                        max_abs_spearman=("abss", "max"),
                        n_trees=("cell_type", "nunique"))
                   .sort_values(["n_splits_as_best", "max_abs_spearman"], ascending=False)
                   .reset_index())
        roll.to_csv(os.path.join(OUT_ROOT, "summary_protein_hits.csv"), index=False)

        rna_best = bdf[bdf["split_type"] == "rna"]
        print(f"\nRNA splits: best-protein |spearman| ranges "
              f"[{rna_best['spearman_vs_split'].abs().min():.2f}, {rna_best['spearman_vs_split'].abs().max():.2f}], "
              f"median {rna_best['spearman_vs_split'].abs().median():.2f}; "
              f"best-protein rank-among-all median {int(rna_best['best_protein_rank_among_all'].median())}.")
    print("Done.")


if __name__ == "__main__":
    main()
