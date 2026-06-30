"""
Adaptive per-batch arcsinh + per-(batch,marker) z-score for COVID ADT protein data.
Follows PREPROCESSING_NOTES.md.

Run (from covid_data_fromtian/):
  LD_PRELOAD=/path/to/conda/pkgs/libstdcxx-14.2.0-hc0a3c3a_1/lib/libstdc++.so.6 \
  /path/to/conda/envs/py_env/bin/python3 \
  04_process_protein/preprocess_protein.py

Outputs written to 04_process_protein/:
  expression_adaptive_arcsinh_batch_zscore.float32.npy
  markers.txt
  batch_adaptive_b.csv
  batch_marker_arcsinh_stats.csv
  processed_marker_summary.csv
  ridges/{marker}.pdf
"""

import os
import sys
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde

# ── paths ──────────────────────────────────────────────────────────────────────
BASE    = os.path.dirname(os.path.abspath(__file__))
DATA    = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data"
EXPR_IN = os.path.join(DATA, "expression_matrix_combined.csv")
META_IN = os.path.join(DATA, "cell_metadata_combined.csv")
OUT_DIR = BASE
RIDGE_DIR = os.path.join(OUT_DIR, "ridges")
os.makedirs(RIDGE_DIR, exist_ok=True)

# k-means parameters (same as preprocess.py)
KMEANS_SUBSAMPLE = 5000
KMEANS_K         = 2
KMEANS_N_INIT    = 5

rng = np.random.default_rng(42)

# markers to plot ridge plots for
RIDGE_MARKERS = [
    "CD19-1",       # B-cells (noted in PREPROCESSING_NOTES)
    "CD3",          # pan-T
    "CD4-1",        # CD4 T
    "CD8",          # CD8 T
    "CD14-1",       # Monocytes
    "CD56_NCAM",    # NK
    "CD16",         # NK/Mono
    "CD20",         # B-cells
    "CD11C",        # Monocytes/DC
    "HLA-DR",       # MHC II
    "HLA-A2",       # unimodal control
]


# ── 1. load data ───────────────────────────────────────────────────────────────
print("Loading metadata...", flush=True)
meta = pd.read_csv(META_IN, usecols=["batch"])
batches_series = meta["batch"].values
n_cells = len(batches_series)
print(f"  {n_cells} cells, {meta['batch'].nunique()} unique batches", flush=True)

print("Loading expression matrix (this takes a few minutes)...", flush=True)
expr_df = pd.read_csv(EXPR_IN, dtype=np.float32)
markers = expr_df.columns.tolist()
n_markers = len(markers)
print(f"  Shape: {expr_df.shape}", flush=True)

assert expr_df.shape[0] == n_cells, f"Row mismatch: expr {expr_df.shape[0]} vs meta {n_cells}"

# work on a float32 numpy array; keep expr_df for raw values needed for ridge plots
raw_arr = expr_df.values.copy()        # (n_cells, n_markers) float32, raw counts
proc_arr = raw_arr.copy()              # will hold arcsinh then z-scored values

unique_batches = sorted(meta["batch"].unique())

# ── 2 & 3 & 4. per-batch b → arcsinh → z-score ────────────────────────────────
batch_b_records   = []
zscore_stat_records = []

for batch in unique_batches:
    mask = (batches_series == batch)
    idx  = np.where(mask)[0]
    n_b  = len(idx)
    print(f"  batch {batch}: {n_b} cells", flush=True)

    batch_raw = raw_arr[idx, :]   # (n_b, n_markers), raw counts

    # --- estimate b ---
    neg_upper_edges = []
    for j in range(n_markers):
        vals = batch_raw[:, j]
        finite = vals[np.isfinite(vals)]
        if len(finite) == 0:
            continue
        n_samp = min(KMEANS_SUBSAMPLE, len(finite))
        samp   = rng.choice(finite, n_samp, replace=False) if n_samp < len(finite) else finite
        km = KMeans(n_clusters=KMEANS_K, n_init=KMEANS_N_INIT, random_state=42)
        km.fit(samp.reshape(-1, 1))
        centers    = km.cluster_centers_.flatten()
        labels     = km.labels_
        lower_idx  = int(np.argmin(centers))
        lower_vals = samp[labels == lower_idx]
        neg_upper_edges.append(float(lower_vals.mean() + 2.0 * lower_vals.std()))

    b_batch = float(np.median(neg_upper_edges))
    batch_b_records.append({"batch": batch, "b": b_batch})
    print(f"    b = {b_batch:.4f}", flush=True)

    # --- arcsinh transform ---
    batch_arcsinh = np.arcsinh(batch_raw / b_batch)   # (n_b, n_markers)

    # --- z-score per marker, record stats ---
    for j, marker in enumerate(markers):
        col    = batch_arcsinh[:, j]
        m      = float(col.mean())
        s      = float(col.std())
        zscore_stat_records.append({
            "batch":        batch,
            "marker":       marker,
            "arcsinh_mean": m,
            "arcsinh_sd":   s,
        })
        denom = s if s > 0 else 1.0
        batch_arcsinh[:, j] = (col - m) / denom

    proc_arr[idx, :] = batch_arcsinh.astype(np.float32)

# ── 5. save outputs ────────────────────────────────────────────────────────────
print("Saving outputs...", flush=True)

np.save(os.path.join(OUT_DIR, "expression_adaptive_arcsinh_batch_zscore.float32.npy"), proc_arr)
print("  saved expression matrix", flush=True)

with open(os.path.join(OUT_DIR, "markers.txt"), "w") as f:
    f.write("\n".join(markers) + "\n")
print("  saved markers.txt", flush=True)

pd.DataFrame(batch_b_records).to_csv(os.path.join(OUT_DIR, "batch_adaptive_b.csv"), index=False)
print("  saved batch_adaptive_b.csv", flush=True)

pd.DataFrame(zscore_stat_records).to_csv(os.path.join(OUT_DIR, "batch_marker_arcsinh_stats.csv"), index=False)
print("  saved batch_marker_arcsinh_stats.csv", flush=True)

summary_rows = []
for j, marker in enumerate(markers):
    col = proc_arr[:, j]
    summary_rows.append({
        "marker":     marker,
        "global_min": float(col.min()),
        "global_max": float(col.max()),
        "global_mean": float(col.mean()),
        "global_sd":  float(col.std()),
    })
pd.DataFrame(summary_rows).to_csv(os.path.join(OUT_DIR, "processed_marker_summary.csv"), index=False)
print("  saved processed_marker_summary.csv", flush=True)

# ── 6. ridge plots ─────────────────────────────────────────────────────────────
print("Generating ridge plots...", flush=True)

CMAP = plt.cm.tab20
batch_colors = {b: CMAP(i / max(len(unique_batches) - 1, 1)) for i, b in enumerate(unique_batches)}


def kde_ridge(ax, values_by_batch, x_grid, title):
    """Draw stacked KDE ridges, one per batch."""
    n = len(values_by_batch)
    spacing = 1.0
    for i, (batch, vals) in enumerate(values_by_batch.items()):
        if len(vals) < 10:
            continue
        try:
            kde = gaussian_kde(vals, bw_method=0.3)
            density = kde(x_grid)
            density = density / density.max()
        except Exception:
            continue
        offset = i * spacing
        ax.fill_between(x_grid, offset, offset + density * 0.9,
                        alpha=0.6, color=batch_colors[batch])
        ax.plot(x_grid, offset + density * 0.9,
                color=batch_colors[batch], lw=0.8)
        ax.text(x_grid[0] - (x_grid[-1] - x_grid[0]) * 0.01, offset + 0.2,
                str(batch), fontsize=6, ha="right", va="bottom")
    ax.set_title(title, fontsize=9)
    ax.set_yticks([])
    ax.spines[["left", "top", "right"]].set_visible(False)


for marker in RIDGE_MARKERS:
    if marker not in markers:
        print(f"  skipping {marker} (not in data)", flush=True)
        continue

    j = markers.index(marker)
    raw_col  = np.log1p(raw_arr[:, j])    # log1p of raw counts
    proc_col = proc_arr[:, j]             # z-scored

    raw_by_batch  = {}
    proc_by_batch = {}
    for batch in unique_batches:
        mask = batches_series == batch
        raw_by_batch[batch]  = raw_col[mask]
        proc_by_batch[batch] = proc_col[mask]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 0.5 * len(unique_batches) + 1.5))

    x_raw  = np.linspace(raw_col.min(),  raw_col.max(),  300)
    x_proc = np.linspace(proc_col.min(), proc_col.max(), 300)

    kde_ridge(ax1, raw_by_batch,  x_raw,  f"{marker} — raw (log1p counts)")
    kde_ridge(ax2, proc_by_batch, x_proc, f"{marker} — processed (z-score)")

    ax1.set_xlabel("log1p(raw count)", fontsize=8)
    ax2.set_xlabel("z-score (arcsinh → z-score)", fontsize=8)
    fig.suptitle(f"Ridge plots: {marker}", fontsize=10, y=1.01)
    plt.tight_layout()

    # safe filename (replace problematic chars)
    safe = marker.replace("/", "_").replace(" ", "_")
    outpath = os.path.join(RIDGE_DIR, f"{safe}.pdf")
    fig.savefig(outpath, bbox_inches="tight")
    plt.close(fig)
    print(f"  saved ridges/{safe}.pdf", flush=True)

# ── 7. verification summary ────────────────────────────────────────────────────
print("\n=== Verification ===", flush=True)
loaded = np.load(os.path.join(OUT_DIR, "expression_adaptive_arcsinh_batch_zscore.float32.npy"))
print(f"  Output shape:  {loaded.shape}  (expected (889838, 192))")
print(f"  Output dtype:  {loaded.dtype}  (expected float32)")
print(f"  Any NaN:       {np.isnan(loaded).any()}")
print(f"  Any Inf:       {np.isinf(loaded).any()}")

b_df = pd.read_csv(os.path.join(OUT_DIR, "batch_adaptive_b.csv"))
print(f"  b values:  min={b_df['b'].min():.4f}  max={b_df['b'].max():.4f}  median={b_df['b'].median():.4f}")
print(f"  (expected: range [2.3135, 13.6043], median ~7.0582)")

summary_df = pd.read_csv(os.path.join(OUT_DIR, "processed_marker_summary.csv"))
print(f"  Post-z-score global mean: {summary_df['global_mean'].mean():.4f}  (approx 0)")
print(f"  Post-z-score global sd:   {summary_df['global_sd'].mean():.4f}  (approx 1)")
print("Done.", flush=True)
