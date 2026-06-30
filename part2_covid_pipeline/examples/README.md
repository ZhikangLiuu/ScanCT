# Part 2 — runnable demo

`demo_prepare_tree.py` is a **zero-dependency** illustration of the `01_prepare_*` →
`02_run_guide_trees.py` step. No real data, no GUIDE binary.

```bash
python demo_prepare_tree.py
```

It fabricates a tiny synthetic single-cell table (cells × a few protein markers × a 3-class severity
label) and writes the per-tree CSV, the GUIDE description file (`tree.dsc`), and the GUIDE control
file (`input.txt`) — the exact handoff each analysis stage makes to GUIDE. Output goes to `_demo_out/`
(git-ignored).

See [`../README.md`](../README.md) for the full 17-stage pipeline.
