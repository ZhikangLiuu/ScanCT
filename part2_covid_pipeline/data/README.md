# Part 2 — data inventory (no data is committed)

This pipeline uses **patient-level single-cell data** that is **not** included in this repository.
Everything below describes what the scripts expect and how to obtain it. Drop these files under a
local data directory and point the scripts at it (placeholder `/path/to/project_root/data`).

## Cohort

- **ISB–Swedish COVID-19 (INCOV) cohort** — single-cell CITE-seq (paired surface protein + RNA) of
  PBMCs. Samples are keyed by blood draw as `INCOVnnn-T{1,2,3}` (patient × time point).
- Disease **status** values: `baseline`, `acute`, `convalescent`, `healthy`.
- ~**194 patients**; ~**889,838 cells**.
- Replace this paragraph with the exact cohort citation/accession when publishing.

## Expected files

| File | Dimensions | Description |
|------|-----------|-------------|
| `metadata.parquet` | 889,838 × 10 | Cell metadata: patient, sample, subbatch, status, `cell_type_detailed`, batch, … |
| `arcsinh_adtnorm.parquet` | 889,838 × 193 | `cell_id` + 192 ADT (surface protein) markers, ADT-normalized. |
| `arcsinh_kmeans_align.parquet` | 889,838 × 193 | `cell_id` + 192 markers, k-means batch-aligned. |
| `timepoint_data/` | 9 CSVs | `meta_/adt_/kmeans_{1,2,3}datapoints.csv` (per time point). |
| `mmc1.xlsx` | — | Clinical metadata; sheet `S1.1 INCOV` has `Blood draw` (`INCOVnnn-Tn`) and `Who Ordinal Scale` (severity). |
| RNA libraries | — | Gene-expression libraries from **ArrayExpress E-MTAB-10129** (see stage `02_rna_combine`). |

## How to obtain

1. **Single-cell protein/metadata** — from the INCOV cohort source (controlled/published access).
   Place the `.parquet` files and `mmc1.xlsx` under your local data directory.
2. **RNA (gene expression)** — public on EBI ArrayExpress **E-MTAB-10129**. Use the provided
   `analyses/02_rna_combine/E-MTAB-10129-unix-aspera.sh` (Aspera) or
   `analyses/02_rna_combine/download_gex_wget.sh` (wget). Set `/path/to/aspera` to your local
   Aspera Connect install.
3. **Upstream alignment/preprocessing** — regenerate the `.parquet` matrices from the raw inputs with
   `../data_processing/` (`1_preprocess.py` → `2_alignment.py` → `3_marker_filter.py`).

## Privacy

Patient-level rows, sample identifiers, and raw matrices must stay out of version control
(enforced by the repo `.gitignore`). Only aggregate metrics and de-identified figures are shippable.
