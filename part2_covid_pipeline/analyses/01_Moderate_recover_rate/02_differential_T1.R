library(dplyr)
library(data.table)

data_dir <- '/path/to/project/2026_work/covid_data_fromtian/data'
tp_dir   <- file.path(data_dir, 'timepoint_data')
out_dir  <- '/path/to/project/2026_work/covid_data_fromtian/01_Moderate_recover_rate'

# ── 1. Load patient group IDs (from 01_group_patients.R) ──────────────────────
g1_ids <- read.csv(file.path(out_dir, 'g1_patients.csv'))$patient
g2_ids <- read.csv(file.path(out_dir, 'g2_patients.csv'))$patient
cat('G1 patients:', length(g1_ids), '| G2 patients:', length(g2_ids), '\n')

# ── 2. Load metadata and filter to T1 cells for G1+G2 ─────────────────────────
cat('Loading metadata...\n')
meta3 <- read.csv(file.path(tp_dir, 'meta_3datapoints.csv'))
meta3$tp_num <- as.integer(sub('.*-', '', meta3$sample))

meta_t1 <- meta3 %>%
  filter(tp_num == 1, patient %in% c(g1_ids, g2_ids)) %>%
  mutate(group = ifelse(patient %in% g1_ids, 'G1', 'G2'))

cat('T1 cells — G1:', sum(meta_t1$group == 'G1'),
    '| G2:', sum(meta_t1$group == 'G2'), '\n')

# ── 3. Load protein marker data and merge ─────────────────────────────────────
cat('Loading kmeans marker data (large file, may take a moment)...\n')
adt <- fread(file.path(tp_dir, 'kmeans_3datapoints.csv'))
marker_cols <- setdiff(colnames(adt), 'cell_id')
cat('Markers:', length(marker_cols), '\n')

# Merge: keep only T1 G1/G2 cells
adt_t1 <- merge(as.data.frame(adt), meta_t1[, c('cell_id', 'patient', 'cell_type_detailed', 'group')],
                by = 'cell_id', all = FALSE)
cat('Merged T1 cells:', nrow(adt_t1), '\n')

# ── 4. Differential analysis per cell type ────────────────────────────────────
cell_types <- sort(unique(adt_t1$cell_type_detailed))
cat('\nCell types found:', paste(cell_types, collapse = ', '), '\n\n')

summary_rows <- list()

for (ct in cell_types) {
  ct_data <- adt_t1[adt_t1$cell_type_detailed == ct, ]
  n_g1 <- sum(ct_data$group == 'G1')
  n_g2 <- sum(ct_data$group == 'G2')

  if (n_g1 == 0 || n_g2 == 0) {
    cat('[SKIP]', ct, '— one group has 0 cells\n')
    next
  }
  cat('[', ct, '] G1 cells:', n_g1, '| G2 cells:', n_g2, '\n')

  g1_cells <- ct_data[ct_data$group == 'G1', marker_cols]
  g2_cells <- ct_data[ct_data$group == 'G2', marker_cols]

  results <- lapply(marker_cols, function(m) {
    wt <- wilcox.test(g1_cells[[m]], g2_cells[[m]], exact = FALSE)
    mean_g1 <- mean(g1_cells[[m]], na.rm = TRUE)
    mean_g2 <- mean(g2_cells[[m]], na.rm = TRUE)
    # log2FC: positive = higher in G1
    log2fc <- log2((mean_g1 + 1e-6) / (mean_g2 + 1e-6))
    data.frame(marker = m, p_value = wt$p.value,
               mean_G1 = mean_g1, mean_G2 = mean_g2,
               log2fc = log2fc,
               n_G1_cells = n_g1, n_G2_cells = n_g2,
               stringsAsFactors = FALSE)
  })
  res_df <- do.call(rbind, results)
  res_df$fdr <- p.adjust(res_df$p_value, method = 'BH')
  res_df <- res_df[order(res_df$fdr, res_df$p_value), ]

  n_sig <- sum(res_df$fdr < 0.05, na.rm = TRUE)
  cat('   Significant markers (FDR < 0.05):', n_sig, '\n')

  # Save per cell type
  ct_safe <- gsub('[^A-Za-z0-9_]', '_', ct)
  out_path <- file.path(out_dir, 'results', paste0('diff_T1_', ct_safe, '.csv'))
  write.csv(res_df, out_path, row.names = FALSE)

  summary_rows[[ct]] <- data.frame(cell_type = ct, n_G1 = n_g1, n_G2 = n_g2,
                                   n_sig_fdr05 = n_sig, stringsAsFactors = FALSE)
}

# ── 5. Print overall summary ──────────────────────────────────────────────────
cat('\n══ SUMMARY ══\n')
summary_df <- do.call(rbind, summary_rows)
print(summary_df)
write.csv(summary_df, file.path(out_dir, 'results', 'summary.csv'), row.names = FALSE)
cat('\nResults saved to:', file.path(out_dir, 'results'), '\n')
