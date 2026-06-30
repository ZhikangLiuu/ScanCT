library(dplyr)
library(data.table)
library(arrow)

base_dir <- '/path/to/project/2026_work/covid_data_fromtian'
tp_dir   <- file.path(base_dir, 'data', 'timepoint_data')
grp_dir  <- file.path(base_dir, '01_Moderate_recover_rate')
rna_dir  <- file.path(base_dir, '02_rna_combine', 'rna_expression')
out_dir  <- file.path(base_dir, '03_combined_data_trees')

# ── 1. Patient IDs ─────────────────────────────────────────────────────────────
g1_ids <- read.csv(file.path(grp_dir, 'g1_patients.csv'))$patient
g2_ids <- read.csv(file.path(grp_dir, 'g2_patients.csv'))$patient
cat('G1:', length(g1_ids), 'patients | G2:', length(g2_ids), 'patients\n')

# ── 2. Marker removal (same 19 markers as 09_status_within_between) ───────────
markers_to_remove <- c(
  'CD1A-1', 'CD66A-C-E', 'CD70-1', 'CD90_Thy1', 'CD319_CRACC',
  'CD336_NKp44', 'CD360_IL-21R', 'HLA-A2',
  'Mouse_IgG1_Isotype-Control', 'Mouse_IgG2a_Isotype-Control',
  'Mouse_IgG2b_Isotype-Control', 'Rat_IgG2b_Isotype-Control',
  'CD124_IL-4RA', 'CD146', 'CD254_TRANCE_RANKL', 'CD21', 'CD22-1', 'IgD', 'CD152_CTLA-4'
)

# ── 3. Cell type map ───────────────────────────────────────────────────────────
cell_type_map <- list(
  CD4T      = 'CD4+ T-cells',
  CD8T      = 'CD8+ T-cells',
  Monocytes = 'Monocytes',
  Bcells    = 'B-cells',
  AllT      = c('CD4+ T-cells', 'CD8+ T-cells', 'Other T-cells')
)

# ── 4. Load protein data ───────────────────────────────────────────────────────
cat('Loading metadata...\n')
meta3 <- read.csv(file.path(tp_dir, 'meta_3datapoints.csv'))
meta3$tp_num <- as.integer(sub('.*-', '', meta3$sample))

cat('Sample name examples:', head(unique(meta3$sample), 5), '\n')

cat('Loading kmeans marker data...\n')
adt <- fread(file.path(tp_dir, 'kmeans_3datapoints.csv'))
all_marker_cols <- setdiff(colnames(adt), 'cell_id')
marker_cols     <- setdiff(all_marker_cols, markers_to_remove)
cat('Markers after removal:', length(marker_cols),
    '(removed', length(intersect(all_marker_cols, markers_to_remove)), ')\n')

# Filter meta to G1+G2, exclude Bad-cells
meta_all <- meta3 %>%
  filter(
    patient %in% c(g1_ids, g2_ids),
    cell_type_detailed != 'Bad-cells'
  ) %>%
  mutate(group = ifelse(patient %in% g1_ids, 'G1', 'G2'))

# Merge protein data
adt_df <- as.data.frame(adt)
merged_prot <- merge(
  meta_all[, c('cell_id', 'patient', 'group', 'tp_num', 'cell_type_detailed', 'sample')],
  adt_df[, c('cell_id', marker_cols)],
  by = 'cell_id', all = FALSE
)
rm(adt, adt_df); gc()
cat('Total protein cells (G1+G2, non-Bad):', nrow(merged_prot), '\n')

# ── 5. Helper: sample name → RNA parquet filename ──────────────────────────────
# Sample format: "{patient}-{timepoint}" e.g. "1-1", "166-3"
sample_to_file <- function(s) {
  parts <- strsplit(s, '-')[[1]]
  sprintf('heathdc118_pbmc_gex_library_%s_%s.parquet', parts[1], parts[length(parts)])
}

# ── 6. Helper: fast per-patient column means ───────────────────────────────────
# Returns matrix (n_patients × n_cols) with rownames = patient IDs
patient_means <- function(df, cols) {
  pats <- sort(unique(df$patient))
  mat  <- matrix(0, nrow = length(pats), ncol = length(cols),
                 dimnames = list(as.character(pats), cols))
  for (pid in pats) {
    rows <- df$patient == pid
    mat[as.character(pid), ] <- colMeans(as.matrix(df[rows, cols, drop = FALSE]))
  }
  mat
}

# ── 7. Helper: write tree_input.csv + tree_input.dsc ─────────────────────────
save_tree <- function(df, out_sub, label) {
  dir.create(out_sub, showWarnings = FALSE, recursive = TRUE)
  cat('\n──', label, '──\n')
  cat('Rows:', nrow(df), '| Features:', ncol(df) - 1, '| Classes:\n')
  print(table(df$Y))

  out_csv <- file.path(out_sub, 'tree_input.csv')
  write.csv(df, out_csv, row.names = FALSE)
  cat('Saved:', out_csv, '\n')

  all_cols  <- colnames(df)
  dsc_lines <- c('"tree_input.csv"', 'NA', '2')
  for (i in seq_along(all_cols)) {
    col_type  <- if (all_cols[i] == 'Y') 'd' else 's'
    dsc_lines <- c(dsc_lines, sprintf('%d "%s" "%s"', i, all_cols[i], col_type))
  }
  out_dsc <- file.path(out_sub, 'tree_input.dsc')
  writeLines(dsc_lines, out_dsc)
  cat('Saved:', out_dsc, '\n')
}

# ── 8. Protein delta column names ──────────────────────────────────────────────
prot_delta_cols <- paste0('prot_', marker_cols)

# ── 9. Main loop: per cell type ───────────────────────────────────────────────
for (type_name in names(cell_type_map)) {
  cat('\n', strrep('=', 60), '\n', sep = '')
  cat('Cell type:', type_name, '\n')
  ct_types <- cell_type_map[[type_name]]

  # Filter protein data to this cell type
  prot_ct <- merged_prot %>% filter(cell_type_detailed %in% ct_types)
  cat('Protein cells:', nrow(prot_ct), '\n')

  # ── Load RNA for this cell type's cells ────────────────────────────────────
  cat('Loading RNA...\n')
  samples_ct <- unique(prot_ct$sample)
  gene_cols  <- NULL

  rna_list <- lapply(samples_ct, function(s) {
    fpath <- file.path(rna_dir, sample_to_file(s))
    if (!file.exists(fpath)) {
      cat('  Warning: RNA file missing for sample', s, '\n')
      return(NULL)
    }
    tmp <- read_parquet(fpath)
    tmp <- tmp[tmp$cell_id %in% prot_ct$cell_id, , drop = FALSE]
    if (nrow(tmp) == 0) return(NULL)
    tmp
  })
  rna_ct <- bind_rows(Filter(Negate(is.null), rna_list))
  rm(rna_list); gc()

  gene_cols <- setdiff(colnames(rna_ct), 'cell_id')
  cat('RNA cells:', nrow(rna_ct), '| Total genes:', length(gene_cols), '\n')

  # ── Load pre-selected HVG list (from 00_select_hvg.R) ────────────────────
  hvg_file  <- file.path(out_dir, paste0('hvg_genes_', type_name, '.txt'))
  hvg_genes <- readLines(hvg_file)
  gene_cols <- intersect(hvg_genes, gene_cols)
  cat('HVG genes loaded and matched:', length(gene_cols), '\n')

  rna_delta_cols_all <- paste0('rna_', gene_cols)

  # Subset rna_ct to HVG columns only before merge (saves memory)
  rna_ct <- as.data.frame(rna_ct)[, c('cell_id', gene_cols)]

  # ── Merge protein + RNA (inner join: keep only cells with both) ────────────
  merged_ct <- inner_join(prot_ct, rna_ct, by = 'cell_id')
  rm(rna_ct); gc()
  cat('Cells with both protein + RNA:', nrow(merged_ct), '\n')

  # ── Analysis 1: Within G1 (stable vs recovery) ────────────────────────────
  g1_ct <- merged_ct %>% filter(patient %in% g1_ids)

  # Per-patient T1 and T2 means — protein
  ref_T1_prot_g1 <- g1_ct %>%
    filter(tp_num == 1) %>%
    group_by(patient) %>%
    summarise(across(all_of(marker_cols), mean, .names = 'ref1_{.col}'), .groups = 'drop')

  ref_T2_prot_g1 <- g1_ct %>%
    filter(tp_num == 2) %>%
    group_by(patient) %>%
    summarise(across(all_of(marker_cols), mean, .names = 'ref2_{.col}'), .groups = 'drop')

  cat('G1 T1 ref patients:', nrow(ref_T1_prot_g1),
      '| T2 ref patients:', nrow(ref_T2_prot_g1), '\n')

  # Per-patient T1 and T2 means — RNA
  cat('Computing G1 RNA reference means...\n')
  T1_g1 <- g1_ct %>% filter(tp_num == 1)
  T2_g1 <- g1_ct %>% filter(tp_num == 2)
  ref_T1_rna_g1 <- patient_means(T1_g1, gene_cols)  # matrix: patients × genes
  ref_T2_rna_g1 <- patient_means(T2_g1, gene_cols)

  # T2 cells: protein delta (vs T1) + RNA delta (vs T1), Y = "stable"
  t2_g1 <- T2_g1 %>% merge(ref_T1_prot_g1, by = 'patient', all.x = TRUE)
  for (m in marker_cols)
    t2_g1[[paste0('prot_', m)]] <- t2_g1[[m]] - t2_g1[[paste0('ref1_', m)]]

  # RNA delta for T2 (vectorized)
  rna_T2_mat  <- as.matrix(t2_g1[, gene_cols])
  ref_T2_rows <- ref_T1_rna_g1[as.character(t2_g1$patient), , drop = FALSE]
  delta_rna_T2 <- rna_T2_mat - ref_T2_rows
  colnames(delta_rna_T2) <- rna_delta_cols_all

  # T3 cells: protein delta (vs T2) + RNA delta (vs T2), Y = "recovery"
  T3_g1 <- g1_ct %>% filter(tp_num == 3)
  t3_g1 <- T3_g1 %>% merge(ref_T2_prot_g1, by = 'patient', all.x = TRUE)
  for (m in marker_cols)
    t3_g1[[paste0('prot_', m)]] <- t3_g1[[m]] - t3_g1[[paste0('ref2_', m)]]

  rna_T3_mat  <- as.matrix(t3_g1[, gene_cols])
  ref_T3_rows <- ref_T2_rna_g1[as.character(t3_g1$patient), , drop = FALSE]
  delta_rna_T3 <- rna_T3_mat - ref_T3_rows
  colnames(delta_rna_T3) <- rna_delta_cols_all

  # Combine into within_data
  t2_base <- t2_g1[, prot_delta_cols]
  t3_base <- t3_g1[, prot_delta_cols]

  within_data <- rbind(
    cbind(Y = 'stable',   as.data.frame(t2_base), as.data.frame(delta_rna_T2)),
    cbind(Y = 'recovery', as.data.frame(t3_base), as.data.frame(delta_rna_T3))
  )
  na_prot <- sum(is.na(within_data[, prot_delta_cols]))
  na_rna  <- sum(is.na(within_data[, rna_delta_cols_all]))
  cat('NAs — protein:', na_prot, '| RNA:', na_rna, '\n')

  # Per-dataset gene filter: remove RNA genes constant across all cells
  rna_var      <- apply(within_data[, rna_delta_cols_all], 2, var)
  keep_rna_w   <- rna_delta_cols_all[rna_var > 0]
  cat('RNA genes kept (within_g1/', type_name, '): ', length(keep_rna_w),
      ' of ', length(gene_cols), '\n', sep = '')

  within_final <- within_data[, c('Y', prot_delta_cols, keep_rna_w)]
  # Standardize all features to unit variance so RNA and protein compete on equal footing
  # (RNA deltas have ~30x higher variance than protein deltas, which inflates RNA chi-squares)
  feat_cols_w <- setdiff(colnames(within_final), 'Y')
  within_final[, feat_cols_w] <- as.data.frame(scale(within_final[, feat_cols_w]))
  save_tree(within_final,
            file.path(out_dir, 'within_g1', type_name),
            paste('within_g1 /', type_name))

  rm(t2_g1, t3_g1, T1_g1, T2_g1, T3_g1, delta_rna_T2, delta_rna_T3,
     rna_T2_mat, rna_T3_mat, ref_T2_rows, ref_T3_rows,
     t2_base, t3_base, within_data, within_final,
     ref_T1_prot_g1, ref_T2_prot_g1, ref_T1_rna_g1, ref_T2_rna_g1,
     g1_ct); gc()

  # ── Analysis 2: Between G1 and G2 at T1→T2 ────────────────────────────────
  # Per-patient T1 means — protein (G1+G2)
  ref_T1_prot_all <- merged_ct %>%
    filter(tp_num == 1) %>%
    group_by(patient) %>%
    summarise(across(all_of(marker_cols), mean, .names = 'ref1_{.col}'), .groups = 'drop')

  cat('Patients with T1 ref (G1+G2):', nrow(ref_T1_prot_all), '\n')

  # Per-patient T1 means — RNA (G1+G2)
  cat('Computing G1+G2 RNA reference means...\n')
  T1_all <- merged_ct %>% filter(tp_num == 1)
  ref_T1_rna_all <- patient_means(T1_all, gene_cols)

  # T2 cells from both groups
  T2_all <- merged_ct %>% filter(tp_num == 2)
  t2_both <- T2_all %>% merge(ref_T1_prot_all, by = 'patient', all.x = TRUE)

  for (m in marker_cols)
    t2_both[[paste0('prot_', m)]] <- t2_both[[m]] - t2_both[[paste0('ref1_', m)]]

  rna_T2_both_mat  <- as.matrix(t2_both[, gene_cols])
  ref_T2_both_rows <- ref_T1_rna_all[as.character(t2_both$patient), , drop = FALSE]
  delta_rna_both   <- rna_T2_both_mat - ref_T2_both_rows
  colnames(delta_rna_both) <- rna_delta_cols_all

  t2_both$Y <- ifelse(t2_both$patient %in% g1_ids, 'G1', 'G2')

  between_data <- cbind(
    Y = t2_both$Y,
    as.data.frame(t2_both[, prot_delta_cols]),
    as.data.frame(delta_rna_both)
  )
  na_prot <- sum(is.na(between_data[, prot_delta_cols]))
  na_rna  <- sum(is.na(between_data[, rna_delta_cols_all]))
  cat('NAs — protein:', na_prot, '| RNA:', na_rna, '\n')

  # Per-dataset gene filter
  rna_var_b    <- apply(between_data[, rna_delta_cols_all], 2, var)
  keep_rna_b   <- rna_delta_cols_all[rna_var_b > 0]
  cat('RNA genes kept (between/', type_name, '): ', length(keep_rna_b),
      ' of ', length(gene_cols), '\n', sep = '')

  between_final <- between_data[, c('Y', prot_delta_cols, keep_rna_b)]
  # Standardize all features to unit variance (same reason as within_final above)
  feat_cols_b <- setdiff(colnames(between_final), 'Y')
  between_final[, feat_cols_b] <- as.data.frame(scale(between_final[, feat_cols_b]))
  save_tree(between_final,
            file.path(out_dir, 'between', type_name),
            paste('between /', type_name))

  rm(T1_all, T2_all, t2_both, delta_rna_both, rna_T2_both_mat, ref_T2_both_rows,
     between_data, between_final,
     ref_T1_prot_all, ref_T1_rna_all,
     merged_ct, prot_ct); gc()
}

cat('\nDone.\n')
