"""
Filter unimodal markers using existing alignment peak results.
Threshold: remove marker if >= 90% of patients are 1-peak
           (alignment.py already demotes to 1-peak if minority cluster < 2%
            OR mode gap < 0.30, so 1-peak patients truly have no second peak)
"""

import os

import pandas as pd

PEAK_SUMMARY = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/alignment_result/alignment_peak_summary.csv"
OUT_DIR      = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/filter"
os.makedirs(OUT_DIR, exist_ok=True)
OUT_SUMMARY  = os.path.join(OUT_DIR, "marker_filter_result.csv")
OUT_KEEP     = os.path.join(OUT_DIR, "markers_to_keep.csv")
OUT_REMOVE   = os.path.join(OUT_DIR, "markers_to_remove.csv")

REMOVE_THRESH = 0.90  # remove if >= 90% of patients are 1-peak

df = pd.read_csv(PEAK_SUMMARY)
df["n_total"]    = df["n_patients_1peak"] + df["n_patients_2peak"] + df["n_patients_3peak"]
df["frac_1peak"] = df["n_patients_1peak"] / df["n_total"]
df["remove"]     = df["frac_1peak"] >= REMOVE_THRESH
df = df.sort_values("frac_1peak", ascending=False)
df.to_csv(OUT_SUMMARY, index=False)

remove_df = df[df["remove"]][["marker", "n_patients_1peak", "n_patients_2peak", "n_patients_3peak", "frac_1peak"]]
keep_df   = df[~df["remove"]][["marker", "n_patients_1peak", "n_patients_2peak", "n_patients_3peak", "frac_1peak"]]

remove_df.to_csv(OUT_REMOVE, index=False)
keep_df.to_csv(OUT_KEEP, index=False)

print(f"Total markers: {len(df)}")
print(f"Remove (frac_1peak >= {REMOVE_THRESH}): {len(remove_df)}")
print(f"Keep:                                   {len(keep_df)}")
print()
print("--- Markers to REMOVE ---")
print(remove_df.to_string(index=False))
print()
print("--- Borderline kept (60-80% are 1-peak) ---")
border = keep_df[keep_df["frac_1peak"] >= 0.60]
print(border.to_string(index=False))
