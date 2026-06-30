library(dplyr)
library(data.table)

data_dir <- '/path/to/project/2026_work/covid_data_fromtian/data'
tp_dir   <- file.path(data_dir, 'timepoint_data')
base_dir <- '/path/to/project/2026_work/covid_data_fromtian/01_Moderate_recover_rate'
tree_dir <- file.path(base_dir, 'tree')

# 17 markers to remove: per-timepoint unimodal union + 4 isotype controls
markers_to_remove <- c(
  'B7-H4', 'CD1D-1', 'CD11A', 'CD27-1', 'CD29', 'CD44-1', 'CD66A-C-E',
  'CD70-1', 'CD85J_ILT2', 'CD86-1', 'CD98', 'HLA-A2', 'TCR-G-D',
  'Mouse_IgG1_Isotype-Control', 'Mouse_IgG2a_Isotype-Control',
  'Mouse_IgG2b_Isotype-Control', 'Rat_IgG2b_Isotype-Control'
)

# ── 1. Load patient group IDs ──────────────────────────────────────────────────
g1_ids <- read.csv(file.path(base_dir, 'g1_patients.csv'))$patient
g2_ids <- read.csv(file.path(base_dir, 'g2_patients.csv'))$patient
cat('G1 patients:', length(g1_ids), '| G2 patients:', length(g2_ids), '\n')

# ── 2. Load metadata, filter to T1 cells for G1+G2, exclude Bad-cells ─────────
cat('Loading metadata...\n')
meta3 <- read.csv(file.path(tp_dir, 'meta_3datapoints.csv'))
meta3$tp_num <- as.integer(sub('.*-', '', meta3$sample))

meta_t1 <- meta3 %>%
  filter(
    tp_num == 1,
    patient %in% c(g1_ids, g2_ids),
    cell_type_detailed != 'Bad-cells'
  ) %>%
  mutate(Y = ifelse(patient %in% g1_ids, 1L, 2L))

cat('T1 cells after filtering — G1 (Y=1):', sum(meta_t1$Y == 1),
    '| G2 (Y=2):', sum(meta_t1$Y == 2), '\n')
cat('Cell types included:', paste(sort(unique(meta_t1$cell_type_detailed)), collapse = ', '), '\n')

# ── 3. Load protein markers, remove 17 unimodal/isotype markers, and merge ────
cat('Loading kmeans marker data...\n')
adt <- fread(file.path(tp_dir, 'kmeans_3datapoints.csv'))
marker_cols <- setdiff(colnames(adt), c('cell_id', markers_to_remove))
cat('Markers after removal:', length(marker_cols),
    '(removed', length(markers_to_remove), ')\n')

adt_t1 <- merge(as.data.frame(adt)[, c('cell_id', marker_cols)],
                meta_t1[, c('cell_id', 'Y')],
                by = 'cell_id', all = FALSE)
cat('Merged cells:', nrow(adt_t1), '\n')

# ── 4. Assemble tree input: Y first, then markers ─────────────────────────────
tree_data <- adt_t1[, c('Y', marker_cols)]

cat('\nClass distribution:\n')
print(table(tree_data$Y))

# ── 5. Save data CSV ───────────────────────────────────────────────────────────
out_csv <- file.path(tree_dir, 'tree_input.csv')
write.csv(tree_data, out_csv, row.names = FALSE)
cat('\nSaved tree data:', nrow(tree_data), 'rows x', ncol(tree_data), 'cols →', out_csv, '\n')

# ── 6. Write DSC file ──────────────────────────────────────────────────────────
out_dsc <- file.path(tree_dir, 'tree_input.dsc')

all_cols <- colnames(tree_data)   # Y, then 175 markers
dsc_lines <- c(
  '"tree_input.csv"',
  'NA',
  '2'
)
for (i in seq_along(all_cols)) {
  col_name <- all_cols[i]
  col_type <- if (col_name == 'Y') 'd' else 's'
  dsc_lines <- c(dsc_lines, sprintf('%d "%s" "%s"', i, col_name, col_type))
}

writeLines(dsc_lines, out_dsc)
cat('Saved DSC file →', out_dsc, '\n')
cat('DSC header (first 5 lines):\n')
cat(paste(head(dsc_lines, 5), collapse = '\n'), '\n')
