library(hdf5r)
library(arrow)
library(Matrix)

h5ad_path  <- '/path/to/project_root/data/COVID19_cohort/INCOV-cv-gene-expression.h5ad'
out_dir    <- '/path/to/project/2026_work/covid_data_fromtian/data'
gex_dir    <- file.path(out_dir, 'INCOV_cv_gex_expression')
dir.create(gex_dir, showWarnings = FALSE)

h <- H5File$new(h5ad_path, mode = 'r')

# ── Helper: decode categorical column ─────────────────────────────────────────
decode_cat <- function(h, col) {
  codes <- h[[paste0('obs/', col)]]$read()
  cats  <- h[[paste0('obs/__categories/', col)]]$read()
  cats[codes + 1]
}

# ── 1. Export obs metadata ─────────────────────────────────────────────────────
cat('Reading obs metadata...\n')
obs <- data.frame(
  cell_id            = h[['obs/_index']]$read(),
  batch              = decode_cat(h, 'batch'),
  batch_info         = decode_cat(h, 'batch_info'),
  cell_type          = decode_cat(h, 'cell_type'),
  cell_type_detailed = decode_cat(h, 'cell_type_detailed'),
  patient            = decode_cat(h, 'patient'),
  sample             = decode_cat(h, 'sample'),
  status             = decode_cat(h, 'status'),
  subbatch           = decode_cat(h, 'subbatch'),
  stringsAsFactors   = FALSE
)
cat('obs:', nrow(obs), 'x', ncol(obs), '\n')
obs_out <- file.path(out_dir, 'INCOV_cv_gex_obs.parquet')
write_parquet(obs, obs_out)
cat('Saved:', obs_out, '\n\n')

# ── 2. Export expression matrix in cell chunks ─────────────────────────────────
# X is stored as CSR (rows = cells), so chunking by cells is efficient
cat('Reading CSR pointers and gene names...\n')
indptr <- h[['X/indptr']]$read()   # length = n_cells + 1
genes  <- h[['var/_index']]$read()
n_cells <- length(indptr) - 1
n_genes <- length(genes)
cat('Matrix:', n_cells, 'cells x', n_genes, 'genes\n')
cat('Non-zero entries:', h[['X/data']]$dims, '\n')

chunk_size <- 5000   # cells per parquet file
n_chunks   <- ceiling(n_cells / chunk_size)
cat('Writing', n_chunks, 'parquet files (', chunk_size, 'cells each) to:', gex_dir, '\n\n')

for (i in seq_len(n_chunks)) {
  cell_start <- (i - 1) * chunk_size + 1
  cell_end   <- min(i * chunk_size, n_cells)
  n_this     <- cell_end - cell_start + 1

  # CSR: rows cell_start..cell_end
  ptr_start <- indptr[cell_start]       # 0-based offset into data/indices
  ptr_end   <- indptr[cell_end + 1]
  n_nz      <- ptr_end - ptr_start

  if (n_nz > 0) {
    chunk_data    <- h[['X/data']][   (ptr_start + 1):(ptr_start + n_nz)]
    chunk_indices <- h[['X/indices']][(ptr_start + 1):(ptr_start + n_nz)]
  } else {
    chunk_data    <- numeric(0)
    chunk_indices <- integer(0)
  }

  # Row pointers relative to this chunk
  chunk_indptr <- indptr[cell_start:(cell_end + 1)] - ptr_start

  # Build sparse then densify
  sp <- sparseMatrix(
    i    = chunk_indices + 1,
    j    = rep(seq_len(n_this), diff(chunk_indptr)),
    x    = chunk_data,
    dims = c(n_genes, n_this),
    dimnames = list(genes, obs$cell_id[cell_start:cell_end])
  )
  dense <- as.data.frame(t(as.matrix(sp)))
  dense <- cbind(cell_id = obs$cell_id[cell_start:cell_end], dense)

  out_path <- file.path(gex_dir, sprintf('chunk_%04d.parquet', i))
  write_parquet(dense, out_path)

  cat(sprintf('Chunk %d/%d (cells %d-%d) -> %s\n', i, n_chunks, cell_start, cell_end, basename(out_path)))
  rm(chunk_data, chunk_indices, chunk_indptr, sp, dense); gc()
}

h$close_all()
cat('\nDone. To read all chunks as one dataset:\n')
cat('  ds <- open_dataset("', gex_dir, '")\n', sep='')
