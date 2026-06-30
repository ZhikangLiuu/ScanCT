#!/path/to/conda/envs/py_env/bin/python3
"""
For each latex.tex decision tree file, extract splitting variables and compute
Pearson correlations against all other biomarkers. Save top 20 per split var
as top20_correlations.csv next to each latex.tex.
"""

import re
import os
import pandas as pd
import numpy as np

BASE = "/path/to/project/2026_work"
COVID = f"{BASE}/covid_data_fromtian"
LATEX_SUBTYPE = f"{BASE}/latex_collection/05_subtype_tree"

CELL_TYPES = ["AllT", "Bcells", "CD4T", "CD8T", "Monocytes"]
VARIANTS = ["tree_g1", "tree_g2", "tree_combined"]

# Each entry: (latex_path, data_path)
PAIRS = [
    # 01_Moderate_recover_rate
    (
        f"{COVID}/01_Moderate_recover_rate/tree/latex.tex",
        f"{COVID}/01_Moderate_recover_rate/tree/tree_input.csv",
    ),
    # 04_tree/remove_timepoint_unimodal
    *[
        (
            f"{COVID}/04_tree/remove_timepoint_unimodal/{v}/latex.tex",
            f"{COVID}/04_tree/remove_timepoint_unimodal/{v}/tree_input.csv",
        )
        for v in VARIANTS
    ],
    # latex_collection/05_subtype_tree (latex) → covid_data_fromtian/05_subtype_tree (data)
    *[
        (
            f"{LATEX_SUBTYPE}/{ct}/{v}/latex.tex",
            f"{COVID}/05_subtype_tree/{ct}/{v}/tree_input.csv",
        )
        for ct in CELL_TYPES
        for v in VARIANTS
    ],
]


def parse_splitting_vars(latex_path: str) -> set[str]:
    """Return resolved biomarker names for all split nodes in a GUIDE latex.tex."""
    content = open(latex_path).read()

    # Split nodes: \texttt{\detokenize{VARNAME}}\\$\leq$
    raw_vars = re.findall(r"\\detokenize\{([^}]+)\}\}\\\\(?:\$\\leq\$)", content)

    # Variable alias key at bottom: \texttt{\detokenize{V1}} = \texttt{\detokenize{actual_name}}
    var_map: dict[str, str] = {}
    for m in re.finditer(
        r"\\texttt\{\\detokenize\{(V\d+)\}\} = \\texttt\{\\detokenize\{([^}]+)\}\}",
        content,
    ):
        var_map[m.group(1)] = m.group(2)

    return {var_map.get(v, v) for v in raw_vars}


def top20_for_pair(latex_path: str, data_path: str) -> None:
    print(f"\n--- {latex_path}")

    if not os.path.exists(latex_path):
        print("  SKIP: latex.tex not found")
        return
    if not os.path.exists(data_path):
        print(f"  SKIP: tree_input.csv not found at {data_path}")
        return

    split_vars = parse_splitting_vars(latex_path)
    if not split_vars:
        print("  SKIP: no splitting variables found")
        return
    print(f"  Split vars ({len(split_vars)}): {sorted(split_vars)}")

    print(f"  Loading {data_path} ...")
    df = pd.read_csv(data_path)
    marker_cols = [c for c in df.columns if c != "Y"]
    df_markers = df[marker_cols]

    valid = sorted(v for v in split_vars if v in df_markers.columns)
    missing = split_vars - set(valid)
    if missing:
        print(f"  WARNING — not in data: {sorted(missing)}")
    if not valid:
        print("  SKIP: no valid split vars")
        return

    print(f"  Computing {len(marker_cols)}×{len(marker_cols)} Pearson correlation matrix ...")
    corr = df_markers.corr(method="pearson")

    rows = []
    for sv in valid:
        if sv not in corr.columns:
            continue
        corr_row = corr[sv].drop(labels=[sv])          # exclude self
        top20 = corr_row.abs().nlargest(20).index       # top 20 by |r|
        for rank, biomarker in enumerate(top20, 1):
            rows.append(
                {
                    "split_var": sv,
                    "rank": rank,
                    "biomarker": biomarker,
                    "pearson_correlation": round(float(corr_row[biomarker]), 6),
                }
            )

    out_path = os.path.join(os.path.dirname(latex_path), "top20_correlations.csv")
    pd.DataFrame(rows).to_csv(out_path, index=False)
    print(f"  Saved → {out_path}  ({len(valid)} split vars × 20 rows)")


if __name__ == "__main__":
    for latex_path, data_path in PAIRS:
        top20_for_pair(latex_path, data_path)
    print("\nAll done.")
