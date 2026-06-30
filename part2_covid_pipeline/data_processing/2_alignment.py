"""
V28 Per-Marker Pool Alignment (Phase A) for COVID CITE-seq protein marker data.
Pipeline: per-patient peak detection (k=1/2/3) → landmark computation
→ within-group warp → cross-group warp.

One case = one (patient, marker) pair.
"""

import os

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

PREPROCESSED = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/expression_matrix_preprocessed.parquet"
METADATA     = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/cell_metadata_combined.csv"
OUT_DIR      = "/path/to/project/2026_work/covid_data_fromtian/data/raw_data/alignment_result"
os.makedirs(OUT_DIR, exist_ok=True)
OUTPUT       = os.path.join(OUT_DIR, "expression_matrix_aligned.parquet")
PEAK_SUMMARY = os.path.join(OUT_DIR, "alignment_peak_summary.csv")
PEAK_DETAIL  = os.path.join(OUT_DIR, "alignment_peak_detail.csv")

KMEANS_SUBSAMPLE  = None  # use all cells — no subsampling
KMEANS_N_INIT     = 5
THRESH_2V1        = 0.67
THRESH_3V2        = 0.40
DEMOTE_K2_GAP     = 0.30
DEMOTE_K3_GAP     = 0.65
MIN_UNIQUE        = 6
MIN_CLUSTER_FRAC  = 0.02
MIN_LM_GAP        = 0.01
ALLOW_3PEAK       = True
WINDOW_MODE_WIDTH = 0.2
VALLEY_HEIGHT_FRAC = 0.15
VALLEY_MIN_RUN_FRAC = 0.15
VALLEY_N_BINS     = 30

# ---------------------------------------------------------------------------
# Peak detection helpers
# ---------------------------------------------------------------------------

def window_mode(vals, width=WINDOW_MODE_WIDTH):
    """Return mean of the densest fixed-width sliding window."""
    lo, hi = vals.min(), vals.max()
    if hi - lo < width:
        return float(vals.mean())
    starts = np.linspace(lo, hi - width, min(500, max(10, int((hi - lo) / (width / 10)))))
    best_count, best_mean = 0, float(vals.mean())
    for s in starts:
        mask = (vals >= s) & (vals < s + width)
        c = mask.sum()
        if c > best_count:
            best_count = c
            best_mean = vals[mask].mean()
    return best_mean


def valley_empty_run(vals, left_center, right_center):
    """Find valley between two cluster centers using longest low-density run."""
    mask = (vals >= left_center) & (vals <= right_center)
    segment = vals[mask]
    if len(segment) < 5:
        return float((left_center + right_center) / 2)
    counts, edges = np.histogram(segment, bins=VALLEY_N_BINS)
    bin_centers = (edges[:-1] + edges[1:]) / 2
    threshold = VALLEY_HEIGHT_FRAC * counts.max()
    min_run = max(1, int(VALLEY_MIN_RUN_FRAC * VALLEY_N_BINS))
    # find longest contiguous run below threshold
    best_run_start, best_run_len = 0, 0
    run_start, run_len = 0, 0
    for i, c in enumerate(counts):
        if c <= threshold:
            if run_len == 0:
                run_start = i
            run_len += 1
            if run_len > best_run_len:
                best_run_len = run_len
                best_run_start = run_start
        else:
            run_len = 0
    if best_run_len >= min_run:
        mid = best_run_start + best_run_len // 2
        return float(bin_centers[mid])
    # fallback: density minimum
    return float(bin_centers[np.argmin(counts)])


def detect_peaks(vals, allow_3peak=ALLOW_3PEAK):
    """Classify vals as 1/2/3-peak case. Returns (pred, centers_sorted)."""
    sample = vals  # use all cells, no subsampling
    X = sample.reshape(-1, 1)

    r1 = KMeans(n_clusters=1, n_init=KMEANS_N_INIT, random_state=42).fit(X)
    r2 = KMeans(n_clusters=2, n_init=KMEANS_N_INIT, random_state=42).fit(X)
    SSE_1, SSE_2 = r1.inertia_, r2.inertia_

    sq_2v1 = 1 - SSE_2 / SSE_1 if SSE_1 > 0 else 0.0

    if allow_3peak:
        r3 = KMeans(n_clusters=3, n_init=KMEANS_N_INIT, random_state=42).fit(X)
        SSE_3 = r3.inertia_
        sq_3v2 = 1 - SSE_3 / SSE_2 if SSE_2 > 0 else 0.0
    else:
        sq_3v2 = 0.0

    if allow_3peak and sq_3v2 > THRESH_3V2:
        pred = 3
    elif sq_2v1 > THRESH_2V1:
        pred = 2
    else:
        pred = 1

    # collect centers for demote checks
    c2 = np.sort(r2.cluster_centers_.flatten())
    mode_gap_2 = c2[1] - c2[0]

    if pred == 3 and allow_3peak:
        c3 = np.sort(r3.cluster_centers_.flatten())
        min_gap_3 = min(c3[1] - c3[0], c3[2] - c3[1])
        if min_gap_3 < DEMOTE_K3_GAP:
            pred = 2
        # check cluster fractions
        labels3 = r3.labels_
        fracs3 = [np.mean(labels3 == i) for i in range(3)]
        if min(fracs3) < MIN_CLUSTER_FRAC:
            pred = 2
        # check unique values
        for i in range(3):
            if len(np.unique(sample[labels3 == i])) < MIN_UNIQUE:
                pred = 2
                break
        # landmark degeneracy
        if pred == 3:
            if (c3[1] - c3[0]) < MIN_LM_GAP or (c3[2] - c3[1]) < MIN_LM_GAP:
                pred = 2

    if pred == 2:
        if mode_gap_2 < DEMOTE_K2_GAP:
            pred = 1
        labels2 = r2.labels_
        fracs2 = [np.mean(labels2 == i) for i in range(2)]
        if min(fracs2) < MIN_CLUSTER_FRAC:
            pred = 1
        for i in range(2):
            if len(np.unique(sample[labels2 == i])) < MIN_UNIQUE:
                pred = 1
                break
        if pred == 2 and mode_gap_2 < MIN_LM_GAP:
            pred = 1

    if pred == 3 and allow_3peak:
        centers = np.sort(r3.cluster_centers_.flatten())
    elif pred == 2:
        centers = c2
    else:
        centers = r1.cluster_centers_.flatten()

    return pred, centers, sample, (r1, r2, r3 if allow_3peak else None)


# ---------------------------------------------------------------------------
# Landmark computation
# ---------------------------------------------------------------------------

def compute_landmarks(vals, pred, centers, sample, km_results):
    """Compute landmark vector for a case."""
    q99 = float(np.percentile(vals, 99))
    r1, r2, r3 = km_results

    if pred == 1:
        mode = window_mode(vals)
        return [0.0, mode, q99]

    if pred == 2:
        labels2 = r2.labels_
        c_lo, c_hi = centers[0], centers[1]
        neg_vals = sample[labels2 == np.argmin(r2.cluster_centers_)]
        pos_vals = sample[labels2 == np.argmax(r2.cluster_centers_)]
        neg_mode = window_mode(neg_vals)
        pos_mode = window_mode(pos_vals)
        valley   = valley_empty_run(vals, c_lo, c_hi)
        return [0.0, neg_mode, valley, pos_mode, q99]

    # pred == 3
    labels3 = r3.labels_
    order = np.argsort(r3.cluster_centers_.flatten())
    c_sorted = r3.cluster_centers_.flatten()[order]
    modes = []
    for i, orig_i in enumerate(order):
        cluster_vals = sample[labels3 == orig_i]
        modes.append(window_mode(cluster_vals))
    v1 = valley_empty_run(vals, c_sorted[0], c_sorted[1])
    v2 = valley_empty_run(vals, c_sorted[1], c_sorted[2])
    return [0.0, modes[0], v1, modes[1], v2, modes[2], q99]


# ---------------------------------------------------------------------------
# Piecewise-linear warp
# ---------------------------------------------------------------------------

def build_warp(src, tgt):
    src = np.array(src, dtype=float)
    tgt = np.array(tgt, dtype=float)
    slopes = np.diff(tgt) / np.maximum(np.diff(src), 1e-12)

    def warp(x):
        if x <= src[0]:
            return tgt[0] + slopes[0] * (x - src[0])
        if x >= src[-1]:
            return tgt[-1] + slopes[-1] * (x - src[-1])
        i = int(np.searchsorted(src, x)) - 1
        i = max(0, min(i, len(slopes) - 1))
        return tgt[i] + slopes[i] * (x - src[i])

    return np.vectorize(warp)


# ---------------------------------------------------------------------------
# Cross-group stitching targets
# ---------------------------------------------------------------------------

def stitch_target(case_pred, majority_pred, majority_template):
    m = majority_template
    if majority_pred == 2:
        # m = [m0, m_neg, m_valley, m_pos, m_q99]
        m0, m1, mb, m2, ma = m
        if case_pred == 1:
            return [m0, m1, ma]
        if case_pred == 3:
            return [m0, m1, m2, ma]
    elif majority_pred == 1:
        m0, m1, ma = m
        if case_pred == 2:
            return [m0, m1, ma, ma + 0.5, ma + 1.0]
        if case_pred == 3:
            return [m0, m1, ma, ma + 0.5, ma + 1.0, ma + 1.5, ma + 2.0]
    elif majority_pred == 3:
        m0, c1, v1, c2, v2, c3, ma = m
        if case_pred == 1:
            return [m0, c1, ma]
        if case_pred == 2:
            return [m0, c1, c3, ma]
    return None


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

print("Loading preprocessed data...")
expr = pd.read_parquet(PREPROCESSED)
print(f"  Shape: {expr.shape}")

print("Loading metadata for patient IDs...")
meta = pd.read_csv(METADATA)
# detect patient column
patient_col = None
for candidate in ['patient', 'Patient', 'sample', 'Sample', 'subject', 'donor']:
    if candidate in meta.columns:
        patient_col = candidate
        break
if patient_col is None:
    raise ValueError(f"Cannot find patient column. Columns: {meta.columns.tolist()}")
print(f"  Using patient column: '{patient_col}'")

# align metadata index to expression matrix rows (both ordered the same)
patients = meta[patient_col].astype(str).values
unique_patients = np.unique(patients)
markers = expr.columns.tolist()
print(f"  {len(unique_patients)} patients, {len(markers)} markers")

arr = expr.values.copy()  # (n_cells, n_markers)

peak_records  = []
detail_records = []  # one row per (patient, marker)

print("Running V28 alignment per marker...")
for m_idx, marker in enumerate(markers):
    if (m_idx + 1) % 20 == 0:
        print(f"  Marker {m_idx+1}/{len(markers)}: {marker}")

    col_vals = arr[:, m_idx]
    cases = {}
    for pat in unique_patients:
        mask = patients == pat
        v = col_vals[mask]
        if len(v) < 20:
            continue
        cases[pat] = (np.where(mask)[0], v)

    if len(cases) == 0:
        continue

    # A.2: detect peaks per patient
    case_preds = {}
    case_lms   = {}
    for pat, (idx, v) in cases.items():
        pred, centers, sample, km_results = detect_peaks(v)
        lm = compute_landmarks(v, pred, centers, sample, km_results)
        case_preds[pat] = pred
        case_lms[pat]   = lm
        detail_records.append({
            'patient': pat,
            'marker':  marker,
            'n_cells': len(v),
            'n_peaks': pred,
        })

    # A.4: group by peak count, compute templates
    groups = {1: [], 2: [], 3: []}
    for pat, pred in case_preds.items():
        groups[pred].append(pat)

    n1 = sum(len(cases[p][0]) for p in groups[1] if p in cases)
    n2 = sum(len(cases[p][0]) for p in groups[2] if p in cases)
    n3 = sum(len(cases[p][0]) for p in groups[3] if p in cases)
    majority_k = max([1, 2, 3], key=lambda k: [n1, n2, n3][k - 1])

    peak_records.append({
        'marker':          marker,
        'n_patients_1peak': len(groups[1]),
        'n_patients_2peak': len(groups[2]),
        'n_patients_3peak': len(groups[3]),
        'frac_2peak':      len(groups[2]) / max(1, len(cases)),
        'majority_peak':   majority_k,
    })

    templates = {}
    for k in [1, 2, 3]:
        pats_k = groups[k]
        if len(pats_k) == 0:
            continue
        lm_matrix = [case_lms[p] for p in pats_k]
        templates[k] = np.mean(lm_matrix, axis=0).tolist()

    # A.5: within-group warp
    warped = {}
    for k in [1, 2, 3]:
        pats_k = groups[k]
        if len(pats_k) == 0:
            continue
        tgt = templates[k]
        for pat in pats_k:
            idx, v = cases[pat]
            src = case_lms[pat]
            if len(src) != len(tgt):
                warped[pat] = v
                continue
            w = build_warp(src, tgt)
            warped[pat] = w(v)

    # A.6: cross-group warp
    maj_tpl = templates[majority_k]
    for k in [1, 2, 3]:
        if k == majority_k:
            continue
        pats_k = groups[k]
        if len(pats_k) == 0:
            continue
        tgt_cross = stitch_target(k, majority_k, maj_tpl)
        if tgt_cross is None:
            continue
        for pat in pats_k:
            v = warped.get(pat, cases[pat][1])
            # re-detect landmarks on within-group warped values for cross-warp
            if k == 1:
                q99 = float(np.percentile(v, 99))
                mode = window_mode(v)
                src_cross = [0.0, mode, q99]
            elif k == 2:
                c_lo = v.min()
                c_hi = v.max()
                mode_v = window_mode(v)
                valley = float(np.median(v))
                src_cross = [0.0, v.min() + 0.1, valley, mode_v, float(np.percentile(v, 99))]
            else:
                q99 = float(np.percentile(v, 99))
                src_cross = [0.0, float(np.percentile(v, 25)), float(np.percentile(v, 50)),
                             float(np.percentile(v, 75)), q99]
            if len(src_cross) != len(tgt_cross):
                continue
            w = build_warp(src_cross, tgt_cross)
            warped[pat] = w(v)

    # write back
    for pat, (idx, _) in cases.items():
        if pat in warped:
            arr[idx, m_idx] = warped[pat]

print("Saving aligned output...")
out_df = pd.DataFrame(arr, columns=markers)
out_df.to_parquet(OUTPUT, index=False)
print(f"  Saved to {OUTPUT}")

print("Saving peak summary...")
pd.DataFrame(peak_records).to_csv(PEAK_SUMMARY, index=False)
print(f"  Saved to {PEAK_SUMMARY}")

print("Saving per-patient peak detail...")
detail_df = pd.DataFrame(detail_records)
# pivot to wide: rows = patients, columns = markers, values = n_peaks
detail_wide = detail_df.pivot(index='patient', columns='marker', values='n_peaks')
detail_wide.to_csv(PEAK_DETAIL)
print(f"  Saved to {PEAK_DETAIL}")
print("Done.")
