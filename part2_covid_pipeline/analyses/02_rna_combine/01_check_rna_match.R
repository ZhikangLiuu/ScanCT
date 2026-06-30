library(data.table)

BASE <- "/path/to/project/2026_work/covid_data_fromtian"
RNA_DIR <- file.path(BASE, "02_rna_combine/rna_data")
MAPPING <- file.path(BASE, "02_rna_combine/barcode_cellid_mapping.csv")

cat("Loading barcode-cellid mapping...\n")
map <- fread(MAPPING, select = "barcode")
known <- map$barcode

rna_files <- list.files(RNA_DIR, pattern = "\\.txt$", full.names = TRUE)
cat(sprintf("Found %d RNA files\n\n", length(rna_files)))

results <- vector("list", length(rna_files))

for (i in seq_along(rna_files)) {
  f <- rna_files[i]
  fname <- basename(f)
  barcodes <- fread(f, select = 1L, skip = 1L, header = FALSE)[[1]]
  n_cells <- length(barcodes)
  n_matched <- sum(barcodes %in% known)
  n_unmatched <- n_cells - n_matched
  results[[i]] <- data.table(
    file = fname,
    n_cells = n_cells,
    n_matched = n_matched,
    n_unmatched = n_unmatched,
    match_pct = round(100 * n_matched / n_cells, 2)
  )
  if (i %% 50 == 0) cat(sprintf("  Processed %d/%d files\n", i, length(rna_files)))
}

res <- rbindlist(results)

cat("\n--- Per-file summary (flagged: match_pct < 95%) ---\n")
flagged <- res[match_pct < 95]
if (nrow(flagged) > 0) {
  print(flagged)
} else {
  cat("No files with match rate < 95%\n")
}

cat("\n--- Overall totals ---\n")
cat(sprintf("Total RNA files:    %d\n", nrow(res)))
cat(sprintf("Total RNA cells:    %d\n", sum(res$n_cells)))
cat(sprintf("Total matched:      %d\n", sum(res$n_matched)))
cat(sprintf("Total unmatched:    %d\n", sum(res$n_unmatched)))
cat(sprintf("Overall match rate: %.4f%%\n", 100 * sum(res$n_matched) / sum(res$n_cells)))

fwrite(res, file.path(BASE, "02_rna_combine/rna_match_report.csv"))
cat("\nReport saved to 02_rna_combine/rna_match_report.csv\n")
