"""
Check per-patient positive cell proportions for each protein marker after alignment.
For each marker, computes a global k-means(k=2) boundary from the aligned data,
then uses that boundary to compute per-patient positive fraction.

Outputs: cluster_proportions_per_patient.csv  (wide: patients as rows, markers as columns)
         cluster_proportion_summary.csv        (per-marker: boundary, mean/std/cv of pos fraction)
"""

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

ALIGNED    = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/expression_matrix_aligned.parquet"
METADATA   = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/cell_metadata_combined.csv"
PEAK_SUM   = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/alignment_peak_summary.csv"
OUT_WIDE   = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/cluster_proportions_per_patient.csv"
OUT_SUM    = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/cluster_proportion_summary.csv"

SUBSAMPLE  = 10000
rng = np.random.default_rng(42)

print("Loading data...")
expr   = pd.read_parquet(ALIGNED)
meta   = pd.read_csv(METADATA, low_memory=False)
peak_sum = pd.read_csv(PEAK_SUM).set_index("marker")

patient_col = next(c for c in ["patient","Patient","sample","Sample"] if c in meta.columns)
patients = meta[patient_col].astype(str).values
unique_patients = np.unique(patients)
markers = expr.columns.tolist()

print(f"  {expr.shape[0]} cells, {len(markers)} markers, {len(unique_patients)} patients")

arr = expr.values  # (n_cells, n_markers)

# Step 1: compute per-marker global k=2 boundary from aligned data
print("Computing global k=2 boundaries per marker on aligned data...")
boundaries = {}
for m_idx, marker in enumerate(markers):
    vals = arr[:, m_idx]
    finite = vals[np.isfinite(vals)]
    sample = finite if len(finite) <= SUBSAMPLE else rng.choice(finite, SUBSAMPLE, replace=False)
    km = KMeans(n_clusters=2, n_init=5, random_state=42)
    km.fit(sample.reshape(-1, 1))
    centers = np.sort(km.cluster_centers_.flatten())
    # boundary = midpoint between the two cluster centers
    boundaries[marker] = float((centers[0] + centers[1]) / 2)
    if (m_idx + 1) % 40 == 0:
        print(f"  {m_idx+1}/{len(markers)} done")

print("Computing per-patient positive fractions...")
records = []
for pat in unique_patients:
    mask = patients == pat
    row = {"patient": pat}
    for m_idx, marker in enumerate(markers):
        boundary = boundaries[marker]
        vals = arr[mask, m_idx]
        pos_frac = float(np.mean(vals > boundary))
        row[marker] = round(pos_frac, 4)
    records.append(row)

wide = pd.DataFrame(records).set_index("patient")
wide.to_csv(OUT_WIDE)
print(f"  Per-patient proportions saved: {wide.shape}")

# Step 2: summary per marker
summary_rows = []
for m_idx, marker in enumerate(markers):
    col = wide[marker].dropna()
    maj_k = peak_sum.loc[marker, "majority_peak"] if marker in peak_sum.index else np.nan
    summary_rows.append({
        "marker":          marker,
        "majority_peak":   maj_k,
        "boundary":        round(boundaries[marker], 4),
        "mean_pos_frac":   round(col.mean(), 4),
        "std_pos_frac":    round(col.std(), 4),
        "cv":              round(col.std() / col.mean(), 3) if col.mean() > 1e-6 else np.nan,
        "min_pos_frac":    round(col.min(), 4),
        "max_pos_frac":    round(col.max(), 4),
        "n_patients":      int(col.count()),
    })

summary = pd.DataFrame(summary_rows).sort_values("cv", ascending=False)
summary.to_csv(OUT_SUM, index=False)
print(f"  Summary saved to {OUT_SUM}")

# quick report
print("\n--- Markers with high cross-patient variation (CV > 1.0) ---")
high_cv = summary[summary["cv"] > 1.0]
print(high_cv[["marker","majority_peak","mean_pos_frac","std_pos_frac","cv"]].to_string(index=False))

print("\n--- Markers with consistent proportions (CV < 0.2) ---")
low_cv = summary[summary["cv"] < 0.2].head(30)
print(low_cv[["marker","majority_peak","mean_pos_frac","std_pos_frac","cv"]].to_string(index=False))

print("\nDone.")