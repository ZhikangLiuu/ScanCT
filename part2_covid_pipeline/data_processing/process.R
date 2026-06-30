library(arrow)
library(readxl)

# ── 1. Load data ──────────────────────────────────────────────────────────────
data_dir <- "/path/to/project/2026_work/covid_data_fromtian/data"
meta <- read_parquet(file.path(data_dir, "metadata.parquet"))
adt  <- read_parquet(file.path(data_dir, "arcsinh_kmeans_align.parquet"))

# ── 2. Count data points (unique samples) per patient ────────────────────────
patient_dp <- unique(meta[, c("patient", "sample")])
dp_count   <- as.data.frame(table(patient_dp$patient))
colnames(dp_count) <- c("patient", "n_datapoints")

# ── 3. Attach data-point count back to metadata ──────────────────────────────
meta <- merge(meta, dp_count, by = "patient", sort = FALSE)

# ── 4. Load WHO Ordinal Scale from mmc1.xlsx ─────────────────────────────────
who_df <- read_excel(file.path(data_dir, "mmc1.xlsx"), sheet = "S1.1 INCOV")
who_df <- who_df[, c("Blood draw", "Who Ordinal Scale")]
colnames(who_df) <- c("blood_draw", "Who_Ordinal_Scale")

# Build blood_draw key: patient=1, sample="1-2" -> "INCOVnnn-T2"
timepoint      <- sub(".*-", "", meta$sample)
meta$blood_draw <- sprintf("INCOV%03d-T%s", as.integer(meta$patient), timepoint)
meta <- merge(meta, who_df, by = "blood_draw", all.x = TRUE)
meta$blood_draw <- NULL

# ── 4b. Clean Who_Ordinal_Scale ───────────────────────────────────────────────
# Rule 1: "<=2" -> 2
# Rule 2: values like "1 or 2" -> take the max numeric value
parse_who <- function(x) {
  x <- trimws(x)
  # Rule 1: handle "<=N" -> N
  x <- sub("^<=\\s*", "", x)
  # Rule 2: split on non-numeric separators, extract all numbers, take max
  nums <- suppressWarnings(as.numeric(unlist(strsplit(x, "[^0-9.]+"))))
  nums <- nums[!is.na(nums)]
  if (length(nums) == 0) return(NA_real_)
  max(nums)
}
meta$Who_Ordinal_Scale <- sapply(meta$Who_Ordinal_Scale, parse_who)

# ── 5. Extract kmeans-align rows for each group using cell_id ─────────────────
cells_1dp <- meta$cell_id[meta$n_datapoints == 1]
cells_2dp <- meta$cell_id[meta$n_datapoints == 2]
cells_3dp <- meta$cell_id[meta$n_datapoints == 3]

adt_1dp <- adt[adt$cell_id %in% cells_1dp, ]
adt_2dp <- adt[adt$cell_id %in% cells_2dp, ]
adt_3dp <- adt[adt$cell_id %in% cells_3dp, ]

cat("Cells with 1 data point:", nrow(adt_1dp), "\n")
cat("Cells with 2 data points:", nrow(adt_2dp), "\n")
cat("Cells with 3 data points:", nrow(adt_3dp), "\n")

# ── 6. Create output folder ───────────────────────────────────────────────────
out_dir <- file.path(data_dir, "timepoint_data")
if (!dir.exists(out_dir)) dir.create(out_dir)

# ── 7. Save kmeans-align subsets as CSV ───────────────────────────────────────
write.csv(adt_1dp, file.path(out_dir, "kmeans_1datapoint.csv"),  row.names = FALSE)
write.csv(adt_2dp, file.path(out_dir, "kmeans_2datapoints.csv"), row.names = FALSE)
write.csv(adt_3dp, file.path(out_dir, "kmeans_3datapoints.csv"), row.names = FALSE)

# ── 8. Save metadata subsets as CSV (with Who_Ordinal_Scale) ─────────────────
meta_1dp <- meta[meta$n_datapoints == 1, ]
meta_2dp <- meta[meta$n_datapoints == 2, ]
meta_3dp <- meta[meta$n_datapoints == 3, ]

write.csv(meta_1dp, file.path(out_dir, "meta_1datapoint.csv"),  row.names = FALSE)
write.csv(meta_2dp, file.path(out_dir, "meta_2datapoints.csv"), row.names = FALSE)
write.csv(meta_3dp, file.path(out_dir, "meta_3datapoints.csv"), row.names = FALSE)

cat("Done. Files saved to", out_dir, "\n")
cat("Who_Ordinal_Scale NA count (1dp):", sum(is.na(meta_1dp$Who_Ordinal_Scale)), "\n")
cat("Who_Ordinal_Scale NA count (2dp):", sum(is.na(meta_2dp$Who_Ordinal_Scale)), "\n")
cat("Who_Ordinal_Scale NA count (3dp):", sum(is.na(meta_3dp$Who_Ordinal_Scale)), "\n")
