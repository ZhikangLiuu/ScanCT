# Part 2 — results

No results are committed (they are patient-derived and large). Each analysis stage, when run,
produces under its own directory:

- **GUIDE trees** — `output.txt` (fitted tree text), `latex.tex` (tree diagram source), `pred.R`,
  `split_variables.txt`, `regressor_name.txt`, `nod_infor.txt`. Per cell type / contrast / tree.
- **Compiled figures** — tree PDFs (from `03_collect_latex.*` + the `latex` env), ridge plots
  (`03_ridge_plot`), UMAP QC (`07_umap_check`).
- **Intermediate tables** — prepared per-tree CSVs and `.dsc` files (data — never committed).

All of the above are excluded by the repo `.gitignore`.

## Reproducing a tree figure

```bash
conda activate latex
export TEXMFHOME=/path/to/home/texmf     # hand-installed .sty packages live here
cd <stage>/<.../tree_gN>/
xelatex -interaction=nonstopmode latex.tex
```

If you want to publish selected figures, vet each one first (tree node labels can carry cohort
counts) and add an explicit whitelist exception to `.gitignore`.
