"""
Ridge plots for all 192 protein markers in the preprocessed CITE-seq data.
Each plot shows 10 randomly selected patients as overlapping density curves.
Saves one PNG per marker into plots/ subfolder.
"""

import os
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as cm

INPUT_EXPR = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/expression_matrix_preprocessed.parquet"
INPUT_META = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/cell_metadata_combined.csv"
PLOT_DIR   = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/plots"

N_PATIENTS = 30
SEED       = 42

os.makedirs(PLOT_DIR, exist_ok=True)

print("Loading data...")
df   = pd.read_parquet(INPUT_EXPR)
meta = pd.read_csv(INPUT_META)
print(f"  Expression: {df.shape},  Metadata: {meta.shape}")

# randomly pick 10 patients
rng = np.random.default_rng(SEED)
all_patients = meta["patient"].unique()
chosen = rng.choice(all_patients, size=N_PATIENTS, replace=False)
print(f"  Selected patients: {chosen.tolist()}")

# build a boolean mask per patient (aligned by row index)
patient_masks = {p: (meta["patient"] == p).values for p in chosen}

markers = df.columns.tolist()
colors  = cm.tab10(np.linspace(0, 1, N_PATIENTS))

print(f"Generating ridge plots for {len(markers)} markers...")

for i, marker in enumerate(markers):
    vals_all = df[marker].values

    fig, axes = plt.subplots(N_PATIENTS, 1, figsize=(7, N_PATIENTS * 1.2), sharex=True)

    x_global = np.linspace(np.nanmin(vals_all), np.nanmax(vals_all), 500)

    for j, (patient, ax) in enumerate(zip(chosen, axes)):
        mask = patient_masks[patient]
        vals = vals_all[mask]
        vals = vals[np.isfinite(vals)]
        if len(vals) >= 10:
            kde = gaussian_kde(vals, bw_method=0.2 / vals.std(ddof=1))
            y   = kde(x_global)
            ax.fill_between(x_global, y, alpha=0.5, color=colors[j])
            ax.plot(x_global, y, color=colors[j], linewidth=1.0)
        ax.axvline(1.381, color="red", linewidth=0.7, linestyle="--")
        ax.set_ylabel(str(patient), fontsize=7, rotation=0, labelpad=55, va="center")
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.set_yticks([])

    axes[-1].set_xlabel("Preprocessed value", fontsize=9)
    fig.suptitle(marker, fontsize=11, y=1.01)

    safe_name = marker.replace("/", "_").replace(" ", "_").replace(":", "_")
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT_DIR, f"{safe_name}.png"), dpi=120, bbox_inches="tight")
    plt.close(fig)

    if (i + 1) % 20 == 0:
        print(f"  {i + 1}/{len(markers)} done")

print(f"All plots saved to {PLOT_DIR}")
