library(arrow)

data_dir  <- '/path/to/project/2026_work/covid_data_fromtian/data'
tp_dir    <- file.path(data_dir, 'timepoint_data')

# ── 1. Load metadata for 3-tp patients ────────────────────────────────────────
meta3 <- read.csv(file.path(tp_dir, 'meta_3datapoints.csv'))

# Extract timepoint number from sample name (e.g. "1-2" → 2)
meta3$tp_num <- as.integer(sub('.*-', '', meta3$sample))

# ── 2. Load ADT marker values ──────────────────────────────────────────────────
adt_all <- read_parquet(file.path(data_dir, 'arcsinh_adtnorm.parquet'))
marker_cols <- setdiff(colnames(adt_all), 'cell_id')

# Merge metadata into ADT (keep only 3-tp cells)
adt <- merge(adt_all, meta3[, c('cell_id', 'patient', 'cell_type_detailed', 'status', 'tp_num')],
             by = 'cell_id', all = FALSE)
cat('3-tp cells after merge:', nrow(adt), '\n')

# ── 3. Compute per-patient TP1 (baseline) mean for each marker ────────────────
tp1_cells <- adt[adt$tp_num == 1, ]
baseline_mean <- aggregate(tp1_cells[, marker_cols],
                           by = list(patient = tp1_cells$patient),
                           FUN = mean)
rownames(baseline_mean) <- baseline_mean$patient

cat('Patients with baseline:', nrow(baseline_mean), '\n')

# ── 4. Subset to TP2 (acute) and TP3 (convalescent) ──────────────────────────
adt_ac_conv <- adt[adt$tp_num %in% c(2, 3), ]
cat('Cells (acute + convalescent):', nrow(adt_ac_conv), '\n')

# ── 5. Subtract patient baseline mean (V_ti - V_t1) ──────────────────────────
# For each cell, subtract the baseline mean of its patient
baseline_for_cells <- baseline_mean[as.character(adt_ac_conv$patient), marker_cols]

adt_corrected <- as.data.frame(as.matrix(adt_ac_conv[, marker_cols]) -
                               as.matrix(baseline_for_cells))

# ── 6. Assemble output dataframe ──────────────────────────────────────────────
# status: acute = 1, convalescent = 0
result <- adt_corrected
result$status    <- ifelse(adt_ac_conv$tp_num == 2, 1L, 0L)
result$cell_type <- adt_ac_conv$cell_type_detailed
result$patient   <- adt_ac_conv$patient

cat('\nOutput dimensions:', nrow(result), 'x', ncol(result), '\n')
cat('Columns (first 5):', paste(colnames(result)[1:5], collapse=', '), '\n')
cat('Last 3 columns:   ', paste(tail(colnames(result), 3), collapse=', '), '\n')
cat('\nStatus distribution:\n')
print(table(result$status))
cat('\nHead (2 rows, first 6 cols + last 3):\n')
show_cols <- c(colnames(result)[1:6], tail(colnames(result), 3))
print(head(result[, show_cols], 2))

# ── 7. Save ───────────────────────────────────────────────────────────────────
out_path <- file.path(data_dir, 'acute_conv_baseline_corrected.csv')
write.csv(result, out_path, row.names = FALSE)
cat('\nSaved to:', out_path, '\n')
