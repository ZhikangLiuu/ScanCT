# Prompt — Narrative Biological Interpretation of GUIDE delta-trees (`05_new_protein_label_trees`)

Use this to generate one publication-register interpretive paragraph per tree (the style of
`tree_narrative.md`). It supersedes `bio_interpretation_prompt.md`, which described a different
analysis (logistic-node trees with Sex/Age covariates) and gets the Y semantics and the delta
direction wrong for these trees.

Fill the `[PASTE …]` blocks for **one tree**, then submit. Repeat per tree.

---

## Step 0 — Gather the four inputs (shell; tcsh)

For a tree at `<DIR>` = `05_new_protein_label_trees/{within_g1|between}/<CellType>/` and its
correlation outputs at `05_new_protein_label_trees/correlation_analysis/results/{within_g1|between}/<CellType>/`:

```tcsh
# (1) Tree structure (decision rules + node classes)
sed -n '/Classification tree:/,/\*\*\*/p' <DIR>/output.txt
# (2) Root chi-squared ranking (which markers associate, incl. those not split on)
grep -A 25 'Top-ranked variables' <DIR>/output.txt
# (3a) Split-node sizes + thresholds (to judge artifact vs substantive, and read node N)
cat <CORR>/split_nodes.csv
# (3b) Per-node co-regulated module — WITHIN-PATIENT (the arbiter), incl. n_eff:
#      top-30 all-variable correlates and the protein-only ranking
awk -F, -v N=<node_id> 'NR==1||$1==N' <CORR>/top30_correlations_wp.csv
awk -F, -v N=<node_id> 'NR==1||($1==N && $10=="True")' <CORR>/protein_ranked_wp.csv
```

Pull (3b) for the **root** and for **1–2 substantive interior nodes** (see Rule 3 for "substantive").

---

## Step 1 — Paste the inputs

**Tree:** `[within_g1 | between] / [CellType]`  (N cells = `[N]`)

**A. Tree structure** (from `output.txt` "Classification tree:" block — rules + terminal classes):
```
[PASTE]
```

**B. Root χ² ranking** (top ~15 from "Top-ranked variables"):
```
[PASTE]
```

**C. Split nodes** (`split_nodes.csv` — node_id, split_var, threshold, n_cells):
```
[PASTE]
```

**D. Within-patient correlation modules** for the root and chosen interior node(s)
(`top30_correlations_wp.csv` rows + `protein_ranked_wp.csv` rows; **include `n_eff_patients`**):
```
[PASTE]
```

---

## Step 2 — The interpretation task

You are an expert immunologist writing for a single-cell COVID-19 multi-omics manuscript. The data
are CITE-seq PBMCs from COVID-19 patients with serial timepoints (baseline→acute→convalescent). A
GUIDE **classification tree** was fit per cell type on **per-cell delta features** — each marker =
`cell_value − mean(that patient's reference-timepoint cells)`. Protein (ADT) is binarized ±1 then
delta'd; RNA is the top-2000 HVG expression delta. Features: `prot_*` (175) and `rna_*` (2000).

**What the tree predicts (do not confuse the two folds):**

| Fold | Classes | Contrast | Printed proportion |
|---|---|---|---|
| `within_g1` | `stable` vs `recovery` | All cells are slow (G1) recoverers. `stable` = T1→T2 delta (still-Moderate, negative control); `recovery` = T2→T3 delta (Moderate→Mild). The tree says *which interval a cell's change-pattern resembles*. | P(`stable`) |
| `between` | `G1` vs `G2` | Both recover; axis is **speed**. T1→T2 delta only. `G1` = slow, `G2` = fast. | P(`G2`) |

Write **one flowing paragraph** (publication register) interpreting this tree, obeying every rule below.

### Hard rules (these are what make the paragraph survive review)

1. **Direction.** For `within_g1`, the two classes use *different reference timepoints*
   (`stable`=T2−T1, `recovery`=T3−T2). Therefore **never read the sign of a split as "the marker
   rose/fell during recovery."** Say the marker **distinguishes / discriminates** the two intervals,
   and state that the actual direction must be read from per-patient T1/T2/T3 trajectories. For
   `between`, both classes share the T1→T2 reference, so directional statements (G1 vs G2) **are**
   valid — make them at face value (e.g. "lower CD31 change associated with slow recovery").

2. **Artifact triage — skip these, do not narrate as biology.** A split is almost certainly
   technical if it has a **near-zero threshold** (|t| ≲ 0.02) on a **sparse/ambient locus**: Ig-V
   (`IGLV/IGHV/IGKV`), TCR-V (`TRDC/TRAV/TRBV/TRGV`), antisense/lincRNA (`AC######.#`, `AL*`, `AP*`,
   `LINC*`, `MIR*`, `*-DT`), or contamination genes (`HBB`, `PF4V1`, `MYL9`, `NRGN`, `TREML1`,
   `CD41`). Build the paragraph around the **substantive** splits (real-magnitude threshold on an
   interpretable immune gene/protein) and the largest nodes. Name the artifact root in one clause if
   it is the literal root, then move on.

3. **"Co-regulated module" only when real.** You may write that a split "leads a co-regulated
   module" **only if** the within-patient (`_wp`) correlates (input D) are (a) biologically coherent
   real genes/proteins (not the sparse/ambient list in Rule 2) **and** (b) supported by an adequate
   `n_eff_patients` (treat **n_eff ≤ ~10 as unreliable** — flag and exclude, do not narrate; the
   README's canonical trap is a 2-patient `CD64=0.81`). If the top correlates are ambient/sparse,
   **do not invent a module** — instead translate the node through its **surface co-phenotype**
   (the `prot_*` co-markers), or state plainly that the node lacks an interpretable module.

4. **Co-state, not causation.** Every correlation is cell-level co-variation. State once that the
   co-markers do **not** reproduce the split (`r_partition`≈0) and are not evidence of a causal
   driver. The stronger basis for any biomarker claim is the marker's own outcome-association (its
   rank in input B), not the correlation.

5. **Surface-biomarker implication.** Where ADT (`prot_*`) markers co-mark the axis, note that these
   antibody-measurable surface proteins are robust to the dropout that afflicts low-abundance
   transcripts — i.e. give a translational handle. Drop cross-lineage protein hits that are obviously
   ambient (e.g. `CD19`/`CD20` on a T-cell tree, `CD66B` on B cells, `CD14` on CD8) — mention you did.

6. **Numbers.** Cite the root χ² (from B) and the within-patient ρ with its `n` (= `n_eff_patients`,
   from D). Keep marker symbols in `\texttt{}` if writing LaTeX. Use real values only; never invent
   a correlate, a ρ, or a module member.

### Paragraph skeleton (adapt, keep it flowing — not bulleted)

> In the `[CellType]` compartment, the primary bifurcation [separating recovery vs maintained-disease
> | separating fast (G2) vs slow (G1) recoverers] is defined by `[marker]` (χ² = […]; Fig. X). [One
> sentence of marker biology + the +/− compartment meaning, OBEYING Rule 1 on direction.] [If a real
> module (Rule 3): "Within-patient correlation (n = […]) shows `[marker]` leading a co-regulated
> `[functional theme]` module — `[gene]` (ρ=…), `[gene]` (ρ=…) … — with surface counterparts
> `[prot]` (ρ=…) …", ELSE translate via surface co-phenotype or state no interpretable module.]
> [Surface-biomarker implication, Rule 5.] [Closing co-state-not-causation clause, Rule 4.]

---

## Step 3 — Self-check before returning

- [ ] Did I state direction as *discrimination* (within_g1) or *valid G1/G2* (between)? No "ISG falls
      in recovery" type claim for within_g1.
- [ ] Is every module member a real gene/protein from input D (none from the Rule-2 sparse list)?
- [ ] Is every module backed by n_eff > ~10? Did I flag/exclude small-n nodes?
- [ ] Did I include the co-state-not-causation clause and at least one χ² and one ρ(n)?
- [ ] Did I drop obvious cross-lineage ambient protein hits?

If a tree has no substantive split and no real module (e.g. an all-Ig-V tree), say so honestly —
"its partitions rest on sparse-gene structure and are not biologically interpretable" — rather than
manufacturing a narrative.
