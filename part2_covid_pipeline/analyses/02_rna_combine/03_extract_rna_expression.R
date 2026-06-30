suppressPackageStartupMessages({
  library(parallel)
  library(data.table)
})

# Usage: Rscript 03_extract_rna_expression.R [n_cores]
args <- commandArgs(trailingOnly = TRUE)
N_CORES <- if (length(args) >= 1) as.integer(args[1]) else 20L
cat(sprintf("Using %d cores\n", N_CORES))

BASE <- "/path/to/project/2026_work/covid_data_fromtian"
RNA_DIR  <- file.path(BASE, "02_rna_combine/rna_data")
MAPPING  <- file.path(BASE, "02_rna_combine/barcode_cellid_mapping.csv")
OUT_DIR  <- file.path(BASE, "02_rna_combine/rna_expression")

dir.create(OUT_DIR, showWarnings = FALSE)

cat("Loading barcode-cellid mapping...\n")
map <- fread(MAPPING)
map[, protein_cell_id := sprintf("cell_%06d", as.integer(sub("cell0*", "", cell_id)))]
map_sub <- map[, .(barcode, protein_cell_id)]  # only needed columns

rna_files <- list.files(RNA_DIR, pattern = "\\.txt$", full.names = TRUE)

# Skip already-done files
pending <- rna_files[!file.exists(
  file.path(OUT_DIR, paste0(sub("\\.txt$", "", basename(rna_files)), ".parquet"))
)]
cat(sprintf("Total: %d files | Already done: %d | Pending: %d\n",
            length(rna_files), length(rna_files) - length(pending), length(pending)))

if (length(pending) == 0L) {
  cat("All files already processed.\n")
  quit(save = "no")
}

# Worker: called once per file in a forked child process
process_one <- function(f) {
  suppressPackageStartupMessages({
    library(data.table)
    library(arrow)
  })
  setDTthreads(1L)  # avoid nested thread contention

  fname_stem <- sub("\\.txt$", "", basename(f))
  out_path   <- file.path(OUT_DIR, paste0(fname_stem, ".parquet"))

  tryCatch({
    dt <- fread(f, header = TRUE, fill = TRUE, showProgress = FALSE)
    setnames(dt, 1L, "barcode")

    matched <- merge(dt, map_sub, by = "barcode", all.x = FALSE)

    if (nrow(matched) == 0L) {
      return(list(file = fname_stem, status = "zero_match", cells = 0L, genes = 0L))
    }

    matched[, barcode := NULL]
    setnames(matched, "protein_cell_id", "cell_id")
    setcolorder(matched, c("cell_id", setdiff(names(matched), "cell_id")))

    write_parquet(matched, out_path)
    return(list(file = fname_stem, status = "ok",
                cells = nrow(matched), genes = ncol(matched) - 1L))
  }, error = function(e) {
    return(list(file = fname_stem, status = paste0("error: ", conditionMessage(e)),
                cells = 0L, genes = 0L))
  })
}

cat(sprintf("Starting parallel extraction (mc.cores = %d)...\n", N_CORES))
t0 <- proc.time()

results <- mclapply(pending, process_one,
                    mc.cores       = N_CORES,
                    mc.preschedule = FALSE)   # dynamic scheduling: faster workers pick up next file

elapsed <- (proc.time() - t0)[["elapsed"]]

# Summary
n_ok         <- sum(sapply(results, `[[`, "status") == "ok")
n_zero       <- sum(sapply(results, `[[`, "status") == "zero_match")
n_err        <- length(results) - n_ok - n_zero

cat(sprintf("\n=== Done in %.1f min ===\n", elapsed / 60))
cat(sprintf("  OK:         %d\n", n_ok))
cat(sprintf("  Zero match: %d\n", n_zero))
cat(sprintf("  Errors:     %d\n", n_err))
cat(sprintf("  Total done: %d / %d\n", length(rna_files) - length(pending) + n_ok, length(rna_files)))

if (n_err > 0L) {
  cat("Error details:\n")
  for (r in results[sapply(results, `[[`, "status") != "ok" &
                    sapply(results, `[[`, "status") != "zero_match"]) {
    cat(sprintf("  %s: %s\n", r$file, r$status))
  }
}

cat(sprintf("\nParquets saved to: %s\n", OUT_DIR))
