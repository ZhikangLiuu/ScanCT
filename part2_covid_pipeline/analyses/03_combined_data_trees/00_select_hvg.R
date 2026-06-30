library(arrow)
library(dplyr)

base_dir <- '/path/to/project/2026_work/covid_data_fromtian'
rna_dir  <- file.path(base_dir, '02_rna_combine', 'rna_expression')
tp_dir   <- file.path(base_dir, 'data', 'timepoint_data')
grp_dir  <- file.path(base_dir, '01_Moderate_recover_rate')
# manual-VST output goes to its own subdir so it never overwrites the canonical
# Seurat HVG lists (00_select_hvg_seurat.R, which writes the stage-root files).
out_dir  <- file.path(base_dir, '03_combined_data_trees', '00_hvg_noseurat')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

g1_ids <- read.csv(file.path(grp_dir, 'g1_patients.csv'))$patient
g2_ids <- read.csv(file.path(grp_dir, 'g2_patients.csv'))$patient
cat('G1:', length(g1_ids), 'patients | G2:', length(g2_ids), 'patients\n')

meta3 <- read.csv(file.path(tp_dir, 'meta_3datapoints.csv'))
meta3 <- meta3 %>%
  filter(patient %in% c(g1_ids, g2_ids), cell_type_detailed != 'Bad-cells')
cat('Total cells (G1+G2, non-Bad):', nrow(meta3), '\n')

cell_type_map <- list(
  CD4T      = 'CD4+ T-cells',
  CD8T      = 'CD8+ T-cells',
  Monocytes = 'Monocytes',
  Bcells    = 'B-cells',
  AllT      = c('CD4+ T-cells', 'CD8+ T-cells', 'Other T-cells')
)

sample_to_file <- function(s) {
  parts <- strsplit(s, '-')[[1]]
  sprintf('heathdc118_pbmc_gex_library_%s_%s.parquet', parts[1], parts[length(parts)])
}

for (type_name in names(cell_type_map)) {
  cat('\n', strrep('=', 60), '\n', sep = '')
  cat('Cell type:', type_name, '\n')
  ct_types    <- cell_type_map[[type_name]]
  meta_ct     <- meta3 %>% filter(cell_type_detailed %in% ct_types)
  samples_ct  <- unique(meta_ct$sample)
  cell_ids_ct <- meta_ct$cell_id
  cat('Samples:', length(samples_ct), '| Cells:', length(cell_ids_ct), '\n')

  # Load RNA expression for all cells of this cell type (all timepoints, G1+G2)
  cat('Loading RNA...\n')
  rna_list <- lapply(samples_ct, function(s) {
    fpath <- file.path(rna_dir, sample_to_file(s))
    if (!file.exists(fpath)) {
      cat('  Warning: RNA file missing for sample', s, '\n')
      return(NULL)
    }
    tmp <- read_parquet(fpath)
    tmp <- tmp[tmp$cell_id %in% cell_ids_ct, , drop = FALSE]
    if (nrow(tmp) == 0) return(NULL)
    tmp
  })
  rna_ct    <- as.data.frame(bind_rows(Filter(Negate(is.null), rna_list)))
  rm(rna_list); gc()
  gene_cols  <- setdiff(colnames(rna_ct), 'cell_id')
  n_rna_cells <- nrow(rna_ct)
  cat('RNA cells:', n_rna_cells, '| Genes:', length(gene_cols), '\n')

  # Compute per-gene stats in memory-efficient chunks (avoids ~10 GB full matrix)
  cat('Computing per-gene statistics...\n')
  chunk_size <- 1000
  n_genes    <- length(gene_cols)
  gene_sums  <- numeric(n_genes)
  gene_means <- numeric(n_genes)
  gene_m2    <- numeric(n_genes)  # E[X^2], used to compute variance

  for (i_start in seq(1, n_genes, by = chunk_size)) {
    i_end  <- min(i_start + chunk_size - 1, n_genes)
    ch_mat <- as.matrix(rna_ct[, gene_cols[i_start:i_end], drop = FALSE])
    gene_sums [i_start:i_end] <- colSums(ch_mat)
    gene_means[i_start:i_end] <- colMeans(ch_mat)
    gene_m2   [i_start:i_end] <- colMeans(ch_mat^2)
    rm(ch_mat)
  }
  rm(rna_ct); gc()

  # ── Step 1: Low-expression filter — keep genes with total expression >= 20 ──
  lef_mask <- gene_sums >= 20
  cat('Low-expression filter (sum >= 20): keeping', sum(lef_mask),
      'of', n_genes, 'genes (removed', sum(!lef_mask), ')\n')

  fnames <- gene_cols [lef_mask]
  fmeans <- gene_means[lef_mask]
  fvars  <- (gene_m2[lef_mask] - fmeans^2) * n_rna_cells / (n_rna_cells - 1)

  # ── Step 2: FindVariableFeatures VST — select top 2000 by standardized variance
  log_mean  <- log1p(fmeans)
  log_var   <- log1p(fvars)
  loess_fit <- loess(log_var ~ log_mean, span = 0.3,
                     control = loess.control(surface = 'direct'))
  dispersion <- log_var - predict(loess_fit, log_mean)

  top_n   <- min(2000L, length(fnames))
  top_idx <- order(dispersion, decreasing = TRUE)[seq_len(top_n)]
  hvg     <- fnames[top_idx]
  cat('HVG selected (VST top', top_n, '):', length(hvg), '\n')

  out_file <- file.path(out_dir, paste0('hvg_genes_', type_name, '.txt'))
  writeLines(hvg, out_file)
  cat('Saved:', out_file, '\n')

  rm(gene_sums, gene_means, gene_m2, lef_mask, fnames, fmeans, fvars,
     log_mean, log_var, loess_fit, dispersion, hvg)
  gc()
}

cat('\nDone.\n')
