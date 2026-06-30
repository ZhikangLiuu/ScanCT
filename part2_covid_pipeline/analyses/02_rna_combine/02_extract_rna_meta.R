library(data.table)
library(arrow)
library(dplyr)

BASE <- "/path/to/project/2026_work/covid_data_fromtian"
RNA_DIR <- file.path(BASE, "02_rna_combine/rna_data")
MAPPING <- file.path(BASE, "02_rna_combine/barcode_cellid_mapping.csv")
META_IN <- file.path(BASE, "data/metadata.parquet")
META_OUT <- file.path(BASE, "02_rna_combine/rna_metadata.parquet")

cat("Loading barcode-cellid mapping...\n")
map <- fread(MAPPING)  # cell_id (cell00001 format), barcode
# Convert cell_id to protein metadata format: cell00001 -> cell_000001
map[, protein_cell_id := sprintf("cell_%06d", as.integer(sub("cell0*", "", cell_id)))]

cat("Loading protein metadata...\n")
meta <- read_parquet(META_IN)
cat(sprintf("  metadata.parquet: %d rows x %d cols\n", nrow(meta), ncol(meta)))

rna_files <- list.files(RNA_DIR, pattern = "\\.txt$", full.names = TRUE)
cat(sprintf("Processing %d RNA files to extract barcodes...\n", length(rna_files)))

all_barcodes <- vector("list", length(rna_files))
for (i in seq_along(rna_files)) {
  all_barcodes[[i]] <- fread(rna_files[i], select = 1L, skip = 1L, header = FALSE, fill = TRUE)[[1]]
  if (i %% 50 == 0) cat(sprintf("  %d/%d done\n", i, length(rna_files)))
}

cat("Combining barcodes and joining to protein cell_ids...\n")
all_bc <- data.table(barcode = unlist(all_barcodes))
cat(sprintf("  Total RNA barcodes: %d\n", nrow(all_bc)))

matched <- merge(all_bc, map[, .(barcode, protein_cell_id)], by = "barcode", all.x = FALSE)
cat(sprintf("  Matched to protein cell_id: %d\n", nrow(matched)))
cat(sprintf("  Unmatched (QC-filtered cells): %d\n", nrow(all_bc) - nrow(matched)))

cat("Joining to protein metadata...\n")
rna_meta <- inner_join(matched, meta, by = c("protein_cell_id" = "cell_id")) %>%
  rename(cell_id = protein_cell_id) %>%
  select(cell_id, batch_info, batch, subbatch, sample, patient,
         cell_type_detailed, status, total_umi_counts, batch_sample)

cat(sprintf("  rna_metadata rows: %d, cols: %d\n", nrow(rna_meta), ncol(rna_meta)))
cat("  Column names:", paste(names(rna_meta), collapse = ", "), "\n")

write_parquet(rna_meta, META_OUT)
cat(sprintf("\nSaved: %s\n", META_OUT))
