# Zhikang COVID-19 Preprocessing Notes

## Dataset Structure

`Data/Zhikang_Covid19` contains one large ADT/protein count dataset, not multiple spatial technologies. The expression file has `889,838` cells and `192` biomarkers. Rows match `cell_metadata_combined.csv` by position. Useful metadata fields are `batch`, `subbatch`, `sample`, `patient`, `status`, and `cell_type_detailed`.

The expression values are raw nonnegative counts. Each row sum equals `total_umi_counts`, so the matrix is not already transformed onto a common marker scale.

## Current Preprocessing

The current output treats `batch` as the within-dataset alignment unit.

1. Estimate one adaptive arcsinh cofactor `b` per batch.
2. Transform every marker in that batch as `arcsinh(x / b_batch)`.
3. Z-score each marker within each batch: `(value - mean_batch_marker) / sd_batch_marker`.

So adaptive arcsinh is batch-level, while z-score is batch-marker-level. The selected `b` values range from `2.3135` to `13.6043`, with median `7.0582`. The saved processed matrix has global marker means near `0` and SDs near `1`.

## Why This Is Hard

Z-scoring is monotone and preserves cell order within each `(batch, biomarker)`, but it does not define biological positivity. If a marker has one negative population only, z-score still forces some cells above `0`. In that case `z > 0` means above the batch-marker mean, not marker-positive.

Rare positive populations are also hard. `CD19-1` has true B-cell signal, but because B cells are rare, the positive population can appear as a long low-density tail in ridge plots rather than a clear second peak.

## Lowest-Level Ties

Some markers have many cells at the same lowest value, usually `0`. This can create a large floor mass and weak density artifacts.

For preprocessing used only for continuous geometry, keep ties as-is. Arcsinh and z-score preserve the tied floor. For algorithms that require clustering or peak detection, a small floor jitter can be used only as a computational device:

`x_floor_jittered = x_floor + Normal(0, small_sigma)`

This should be recorded explicitly and should not be used to claim biological ranking among originally tied cells. If rank preservation is critical, tied cells should remain tied or be treated as having undefined internal order.

## Negative Inputs

This dataset has no negative values, so no pre-shift was applied. If future input contains negative values, arcsinh can mathematically accept them, but our adaptive `b` estimation assumes a nonnegative count-like scale. The recommended treatment is per `(batch, biomarker)` pre-shift:

`x_shifted = x - min(x) + eps`, only when `min(x) < 0`.

Use a small `eps`, such as `0.01`. Record the shift values. This preserves within-marker order while making lower-cluster estimation comparable to count data.

## Positivity Calls

Do not use `z > 0` as a marker-positive threshold. A safer interpretation is:

- processed value: continuous normalized abundance;
- high tail: candidate positive signal;
- positive call: requires extra evidence.

Extra evidence can include peak separation, tail mass, expected cell-type enrichment, and marker-specific biology. For example, high `CD19-1` is enriched in annotated B cells, supporting a true positive tail.

## Output Files

- `expression_adaptive_arcsinh_batch_zscore.float32.npy`: processed cell-by-marker matrix.
- `markers.txt`: matrix column order — the full **192** protein markers (input to `create_combined_dataset.py`).
- `batch_adaptive_b.csv`: adaptive batch cofactors.
- `batch_marker_arcsinh_stats.csv`: means and SDs used for z-score.
- `processed_marker_summary.csv`: post-transform range checks.
- `ridges/`: raw versus processed ridge plots for selected biomarkers.

**Two marker lists — don't confuse them:** `markers.txt` is the full **192**-marker column order written
here by `preprocess_protein.py`. After `create_combined_dataset.py` inner-joins the protein labels with the
RNA HVG features, `data_result/protein_markers.txt` lists the **175** protein markers actually retained in
`combined.parquet` (the rest drop out in the join/filter); `data_result/rna_genes.txt` lists the RNA genes kept.
