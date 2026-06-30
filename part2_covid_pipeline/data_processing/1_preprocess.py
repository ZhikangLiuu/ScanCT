"""
Adaptive Per-Dataset Transform (Step 1) for COVID CITE-seq protein marker data.
Pipeline: pre-shift → compute b → arcsinh(x/b) → +0.5 shift → floor jitter
"""

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

INPUT        = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/expression_matrix_combined.csv"
OUTPUT       = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/expression_matrix_preprocessed.parquet"
CLUSTER_OUT  = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/cluster_sizes.csv"

KMEANS_SUBSAMPLE = 5000
KMEANS_K         = 2
KMEANS_N_INIT    = 5
JITTER_THRESHOLD = 0.05   # floor dominates if >= 5% of cells share the value
JITTER_SIGMA     = 0.05   # absolute sigma (CITE-seq / TNBC path)
UNIFORM_SHIFT    = 0.5

rng = np.random.default_rng(42)


def preshift(df):
    """Step 1.0: shift markers with negative min so that min -> 0.01."""
    for col in df.columns:
        min_val = df[col].min()
        if min_val < 0:
            df[col] = df[col] - min_val + 0.01
    return df


def compute_b(df):
    """
    Step 1.1: compute per-dataset scale anchor b.
    For each marker: subsample -> k-means(k=2) -> lower cluster -> mean + 2*std -> neg_upper_edge
    b = median(neg_upper_edge across all markers)
    Also records cluster sizes to cluster_sizes.csv so bimodality can be assessed.
    """
    neg_upper_edges = []
    cluster_records = []
    for col in df.columns:
        vals = df[col].values
        finite = vals[np.isfinite(vals)]
        if len(finite) == 0:
            continue
        sample = finite if len(finite) <= KMEANS_SUBSAMPLE else rng.choice(finite, KMEANS_SUBSAMPLE, replace=False)
        km = KMeans(n_clusters=KMEANS_K, n_init=KMEANS_N_INIT, random_state=42)
        km.fit(sample.reshape(-1, 1))
        centers = km.cluster_centers_.flatten()
        labels  = km.labels_
        lower_idx = np.argmin(centers)
        upper_idx = 1 - lower_idx
        lower_vals = sample[labels == lower_idx]
        upper_vals = sample[labels == upper_idx]
        neg_upper_edge = lower_vals.mean() + 2 * lower_vals.std()
        neg_upper_edges.append(neg_upper_edge)
        cluster_records.append({
            'marker':           col,
            'neg_cluster_n':    len(lower_vals),
            'pos_cluster_n':    len(upper_vals),
            'neg_cluster_frac': len(lower_vals) / len(sample),
            'pos_cluster_frac': len(upper_vals) / len(sample),
            'neg_center':       centers[lower_idx],
            'pos_center':       centers[upper_idx],
            'neg_upper_edge':   neg_upper_edge,
        })
    b = float(np.median(neg_upper_edges))
    print(f"  b = {b:.6f}  (median neg_upper_edge across {len(neg_upper_edges)} markers)")
    pd.DataFrame(cluster_records).to_csv(CLUSTER_OUT, index=False)
    print(f"  cluster sizes saved to {CLUSTER_OUT}")
    return b


def arcsinh_transform(df, b):
    """Step 1.2: x -> arcsinh(x / b)"""
    return np.arcsinh(df.values / b)


def floor_jitter(arr, col_names):
    """
    Step 1.4: for each marker, if >= 5% of cells share the most common value (floor),
    add Gaussian noise N(0, JITTER_SIGMA) to those cells.
    """
    n_cells = arr.shape[0]
    for j, col in enumerate(col_names):
        vals = arr[:, j]
        unique, counts = np.unique(np.round(vals, 10), return_counts=True)
        floor_val = unique[np.argmax(counts)]
        if counts.max() / n_cells >= JITTER_THRESHOLD:
            mask = np.abs(vals - floor_val) < 1e-9
            arr[mask, j] += rng.normal(0, JITTER_SIGMA, mask.sum())
    return arr


print("Loading data...")
df = pd.read_csv(INPUT)
print(f"  Shape: {df.shape}")

print("Step 1.0: pre-shift negative markers...")
df = preshift(df)

print("Step 1.1: computing dataset scale anchor b...")
b = compute_b(df)

print("Step 1.2: arcsinh(x / b) transform...")
arr = arcsinh_transform(df, b)

print("Step 1.3: uniform +0.5 shift...")
arr = arr + UNIFORM_SHIFT

print("Step 1.4: floor jitter...")
arr = floor_jitter(arr, df.columns.tolist())

print("Saving output...")
out_df = pd.DataFrame(arr, columns=df.columns)
out_df.to_parquet(OUTPUT, index=False)
print(f"Done. Saved to {OUTPUT}")
