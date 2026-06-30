base_dir <- "/path/to/project/2026_work/covid_data_fromtian/05_new_protein_label_trees"
out_dir  <- file.path(base_dir, "tree")

analyses       <- c("between", "within_g1")
cell_type_dirs <- c("CD4T", "CD8T", "Monocytes", "Bcells", "AllT")

for (analysis in analyses) {
  for (ct in cell_type_dirs) {
    src <- file.path(base_dir, analysis, ct, "latex.tex")
    if (!file.exists(src)) {
      cat(sprintf("[SKIP] %s/%s/latex.tex not found\n", analysis, ct))
      next
    }

    dst_dir <- file.path(out_dir, analysis, ct)
    dir.create(dst_dir, recursive = TRUE, showWarnings = FALSE)
    file.copy(src, file.path(dst_dir, "latex.tex"), overwrite = TRUE)
    cat(sprintf("[OK]   %s/%s/latex.tex\n", analysis, ct))
  }
}

cat("\nDone.\n")
