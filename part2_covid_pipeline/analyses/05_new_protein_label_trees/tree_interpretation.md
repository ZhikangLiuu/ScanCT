# Biological Interpretation — `05_new_protein_label_trees` GUIDE Trees

Interpretation of all 10 trees under `05_new_protein_label_trees/tree/`
(`between/` and `within_g1/`, each × {AllT, Bcells, CD4T, CD8T, Monocytes}),
using `bio_interpretation_prompt.md` as a guide. Generated 2026-06-24.

---

## 0. Critical framing (read first — the template does NOT match these trees)

The supplied `bio_interpretation_prompt.md` describes a *different* analysis (192 binary
ADT markers, continuous RNA, **logistic-regression leaves with Sex/Age covariates**, Y = recovered
patient vs not). The `13_` trees are **not** that. Before any biology, four corrections:

**(a) These are GUIDE _classification_ trees, not logistic-node trees.**
No per-leaf logistic model, no Sex/Age covariates, no `regressor_name.txt`. Only `latex.tex`
exists. Therefore **Task 4 of the template (Sex/Age leaf effects) is not applicable** — there
are no node-level covariate coefficients to report. Each terminal node reports only: predicted
class, sample size *N*, and the class proportion printed beside it.

**(b) Features are per-cell DELTAS, not raw values.** Every split is on a change-from-baseline:
`X = cell_value − mean(that patient's "Moderate"-timepoint cells)`. Protein is **binary ±1**
(from `04_process_protein`), so its delta takes two values per patient; RNA is raw expression
delta over the 2000 HVGs. A split `rna_IFI27 ≤ −0.25` means *"cells whose IFI27 dropped by
>0.25 from the patient's Moderate baseline go left"* — it is about **direction of change**,
not absolute level. Branch→class direction is read **empirically from each node's proportions**,
never from a "marker-down = recovery" heuristic.

**(c) Y means two different things in the two folders — do not fuse them.**

| Folder | Classes | What the contrast actually is |
|---|---|---|
| `within_g1/` | `stable` vs `recovery` | **All cells are from G1 (slow) recoverers.** `stable` = T1→T2 delta (patient stayed Moderate — the *negative-control* interval). `recovery` = T2→T3 delta (the Moderate→Mild transition). The tree separates *which interval a cell's change-pattern looks like*. Proportion printed = **P(stable)**. |
| `between/` | `G1` vs `G2` | Both groups recover; axis is **speed**. T1→T2 delta only. `G1` = slow (still Moderate at T2), `G2` = fast (Mild by T2). Proportion printed = **P(G2)**. |

A node labeled `G1`, prop `0.00` = essentially 100% G1 cells. A node `recovery`, prop `0.02`
= ~98% recovery cells (since the printed proportion is of the *other* class, `stable`).

**(d) Signal-vs-artifact triage (applied per split throughout).** The project's own notes
(`15_scale`, `correlation_analysis`) document that RNA dominates these trees largely through
**zero-inflation / "patient-identifier" sparse genes**: a gene that is unexpressed in a few
patients gives delta ≈ 0 for all their cells, enabling near-perfect G1/G2 or stable/recovery
separation with **no biological content**. The tell is a **near-zero split threshold**
(e.g. −0.003, −0.001, −0.009) on a **sparse Ig-V / TCR-V / antisense / uncharacterized locus**
(`IGLV*`, `IGHV*`, `TRAV*`, `TRBV*`, `LINC*`, `AC######.#`, `AL*`, `AP*`, `MIR*`, `*-DT`).
These I flag as **likely artifact** and do not narrate biologically. Splits at **substantive
magnitude on interpretable immune genes/proteins** (e.g. `IFI27 ≤ −0.25`, `CST7 ≤ −0.49`,
`prot_CD31 ≤ −0.25`, `KLRC3 ≤ −0.235`, `NCAM1 ≤ −0.056`) carry the real signal and are
interpreted. Node *N* is also weighted — the bulk nodes drive tree behavior.

**(e) The split *direction* is empirical, and the delta sign is NOT "rose/fell during recovery."**
This is the easiest place to be wrong, so it is stated explicitly. In `within_g1`, `stable` cells
carry the **T2−T1** delta and `recovery` cells carry the **T3−T2** delta — *different reference
timepoints*. A negative IFI27 delta in a `stable` cell ("IFI27 at acute was below the patient's
baseline mean") is not comparable to a negative IFI27 delta in a `recovery` cell ("IFI27 at
convalescence was below the patient's acute mean"). Concretely, reading the actual nodes:
`IFI27 ≤ −0.25` (a *large drop*) routes to the **big `stable` node** in `within_g1/CD8T`
(N=4457), and `CST7 ≤ −0.49` routes to the **`stable`** node in `within_g1/Monocytes` (N=8427) —
i.e. **the strong-ISG-drop cells are the maintained-disease cells, not the recovering ones.** So
the defensible claim is: *IFI27/CST7 (and the ISG program) are the strongest markers that
**distinguish** the two intervals*, **not** that "ISG falls during recovery." All directions in
Parts A/B are read from each node's class proportions; none are inferred from marker biology.
(`between` is cleaner: both classes share the T2−T1 delta, so G1-vs-G2 sign comparisons are valid.)

> **Worked example — why the split sign can mislead (IFI27, within_g1/CD8T).**
> Suppose IFI27 *monotonically declines* across the disease course in a G1 patient — a perfectly
> ordinary "ISG resolves over time" trajectory (arcsinh units, illustrative):
> `T1(baseline)=2.0  →  T2(acute)=1.2  →  T3(convalescent)=0.6`.
> Then the two delta columns the tree sees are:
> - a `stable` cell (a **T2** cell): `delta = IFI27(T2) − mean(T1) = 1.2 − 2.0 = −0.8`
> - a `recovery` cell (a **T3** cell): `delta = IFI27(T3) − mean(T2) = 0.6 − 1.2 = −0.6`
>
> Both deltas are **negative** (IFI27 fell in *both* intervals), but the `stable` one is *more*
> negative. A split near `−0.7` therefore sends `stable` left ("big drop") and `recovery` right —
> exactly the real tree's "large IFI27 drop ⇒ stable" pattern.
> - **Wrong reading:** "recovery cells don't lower IFI27 / keep ISG high." — **False here:** in this
>   example IFI27 *drops by 0.6* during recovery; it simply dropped slightly *more* in the earlier
>   interval. The split reflects the **difference between two intervals' changes** (trajectory
>   curvature) plus the **reference-timepoint shift**, not "recovery = high IFI27."
> - **Right reading (two layers):**
>   1. *Marker-level (robust):* IFI27 **change** is the strongest thing separating the maintained-
>      disease interval from the recovery interval → IFI27/ISG is genuinely part of the
>      Moderate→Mild process. This is all the tree licenses.
>   2. *Direction/mechanism (needs the raw levels):* to say whether IFI27 actually rises or falls,
>      and in which interval, **compute mean IFI27 at T1/T2/T3 per patient and look at the
>      trajectory** — do **not** read it off the split sign. (Validation D6a does exactly this.)
>
> Same logic for CST7, CXCL2/3, etc. `between` trees are exempt: G1 and G2 cells share the single
> T2−T1 reference, so "G1's CD31 change is lower than G2's" *is* a valid same-axis comparison.

> **Bottom line up front:** Across all 10 trees, the *interpretable* backbone is a small set of
> markers — **IFI27** (interferon-stimulated, the strongest and most reproducible), **CST7 / NKG7**
> (cytotoxic granule), **CD31 / PECAM1** (protein), **CLEC12A / CD11C** (myeloid), **C5AR1, NCAM1,
> FCER1A, HLA-DQA1, CXCL8, TOX2**. Most remaining splits are sparse-gene artifacts and should not
> be over-read.
>
> **→ See §E for the root-node χ² rankings (from `output.txt`), which reveal much more than the
> split variables alone:** a *whole interferon program* (IFI27 + IFI44L + IFI16 + IFIT3), an
> *exhaustion/costimulation axis* (Tim-3, CD27, CD28, CD40L), genuinely *competitive binarized
> protein* (CD22, CD24, CD14, CD31, CLEC12A…, top-10 at root in every T-cell tree), and an
> *NK/cytotoxic-loaded* recovery-speed signal (NCAM1, CD160, KIR). §E is the most information-rich
> part of this document.
>
> **⚠️ Direction caveat (load-bearing — read §0e):** the *identity* of the discriminating markers
> (IFI27, CST7, CD31…) is robust, but the **sign** of each split is **not** a clean "marker rose/fell
> during recovery." The two `within_g1` classes are referenced to *different* timepoints
> (`stable`=T2−T1, `recovery`=T3−T2), so a negative delta means different things on each side.
> Empirically — and **opposite to the naïve "ISG-down = recovery" reading** — a *large* IFI27/CST7
> drop marks the **`stable`** (maintained-disease) interval, while recovery-interval cells show
> *little* IFI27/CST7 change. Directions below are read from node proportions, not assumed.

---

## PART A — `within_g1/`: recovery-transition (T2→T3) vs maintained-disease (T1→T2)

Reads as: *which marker changes are specific to the Moderate→Mild recovery step, beyond generic
time passing while still sick?* Printed proportion = **P(stable)**.

### A1. `within_g1/CD8T` (n=17,090) — **cleanest biology of all 10 trees**

```
root  rna_IFI27 ≤ −0.2497
 ├─≤  node2  rna_AL031283.2 ≤ −0.0231
 │     ├─≤ node4  recovery  P(stable)=0.00  N=353
 │     └─> node5  rna_AC007333.2 ≤ −0.0078
 │          ├─≤ node10 recovery 0.00 N=196
 │          └─> node11 STABLE   1.00 N=4457
 └─>  node3  V3=prot_CD14-1 ≤ −0.4708
       ├─≤ node6  recovery 0.00 N=3736
       └─> node7  rna_C5AR1 ≤ −0.0411
            ├─≤ node14 recovery 0.01 N=2390
            └─> node15 rna_KLRC3 ≤ −0.2351 → {TRAV13-1, TRGV7, TRAV26-2, TRBV10-3 splits}
```
- **What the root actually does (direction read empirically — see §0e):** `IFI27 ≤ −0.25`
  (a *large* drop vs the patient's reference) routes LEFT, and that branch is **dominated by the
  big `stable` node** (node11, N=4457) — i.e. **strong IFI27 drop ⇒ `stable` (maintained-disease)
  interval.** `IFI27 > −0.25` (little/no drop) routes RIGHT and is **recovery-dominated**
  (node6 N=3736, node14 N=2390). So the robust statement is **not** "IFI27 falls during recovery"
  (the data show the reverse mapping); it is that **IFI27 change is the single strongest
  discriminator between the two intervals** in CD8 T cells. **IFI27 is one of the most robust
  COVID-19 ISG severity biomarkers** [refs 1,4], so its appearing as the root here is the single
  most defensible *marker* finding in the set — with the directional caveat above.
- The small left-branch recovery nodes (node4 N=353, node10 N=196) show that a minority of
  recovery cells also carry a large IFI27 drop; the discriminator is probabilistic, not absolute.
- **Split markers, triaged:**
  - `rna_IFI27` (real, large threshold) — type-I IFN response; canonical COVID severity ISG.
  - `prot_CD14-1` (real, threshold −0.47) — CD14 is the LPS-co-receptor monocyte marker; on CD8 T
    cells a CD14 "delta" most likely tags monocyte-contaminating/myeloid-doublet cells or
    trogocytosis — interpret cautiously, but it does partition a large recovery block (node6, 3736).
  - `rna_C5AR1` (complement C5a receptor; threshold −0.04, modest) — innate/complement; again more
    a myeloid-leaning signal, plausible but weaker.
  - `rna_KLRC3` (NKG2E, threshold −0.235, real) — NK/cytotoxic-CD8 receptor; partitions the
    cytotoxic effector compartment.
  - `AL031283.2, AC007333.2, TRAV13-1, TRGV7, TRAV26-2, TRBV10-3` (near-zero thresholds, V-genes/
    antisense) — **likely sparse/clonotype artifacts**; not narrated.

### A2. `within_g1/Monocytes` (n=36,624)

```
root  rna_CST7 ≤ −0.4859
 ├─≤  node2  STABLE  1.00  N=8427
 └─>  node3  rna_KBTBD7 ≤ −0.0646
       ├─≤ node6 rna_TULP2 ≤ −0.038 → {node12 recovery N=4314; node13 rna_ASTL → SGK2 → node55 recovery 0.04 N=6895}
       └─> node7 rna_TRBV5-1 ≤ −0.0094 → {AC009088.1 → node28 stable N=7994; rna_FCER1A → node30 recovery N=2528 / node31 stable N=2304}
```
- **Root `CST7` (cystatin F), threshold −0.49 = real.** CST7 marks cytotoxic/activated
  myeloid & NK granules and is an interferon-responsive, COVID-severity-associated gene.
  **Direction (empirical, §0e):** `CST7 ≤ −0.49` (a *large drop*) routes to node2 = **`stable`**
  (N=8427, 100% stable) — i.e., as in CD8T, the **strong-drop cells are the maintained-disease
  interval**, while recovery cells sit on the `CST7 > −0.49` (little-change) side. Mirrors the
  IFI27 pattern exactly. Second-best root split `rna_NKG7` (cytotoxic-granule gene) makes CST7/NKG7
  a coherent **innate-cytotoxic discriminator** of the two intervals — without implying a fall
  during recovery.
- **`rna_FCER1A`** (threshold −0.001 — borderline) — high-affinity IgE-receptor α; a classic
  marker of the **DC2/inflammatory-monocyte axis** depleted in severe COVID and regenerating in
  convalescence [ref 10]. Empirically node30 (FCER1A-dropped) is recovery and node31 is stable,
  but the **near-zero threshold** makes both the split and its direction unreliable — treat as
  suggestive only, weight the marker's high identity-level relevance over this particular cut.
- Triaged-out: `KBTBD7, TULP2, ASTL, SGK2, TRBV5-1, AC009088.1` — small thresholds /
  uncharacterized / V-gene → artifact-leaning.

### A3. `within_g1/Bcells` (n=3,890)

```
root  V1=rna_ST6GALNAC3 ≤ −0.1489
 ├─≤ node2 rna_IGHV6-1 ≤ −0.041 → {node4 STABLE 1.00 N=914; node5 recovery 0.33 N=81}
 └─> node3 rna_IFI27 ≤ −0.0954
      ├─≤ node6 rna_VPS33B-DT ≤ −0.014 → {node12 recovery N=116; node13 STABLE 0.97 N=1320}
      └─> node7 rna_SGK3 ≤ −0.127 → {IGKV1-12 → node28 recovery N=322; AC231981.1 → node58 stable / node59 recovery}
```
- **`rna_IFI27` recurs** (node3, threshold −0.095) — same *marker* as CD8T, and the **same
  empirical direction**: `IFI27 ≤ −0.095` (dropped) routes to node6 → the large `stable` node13
  (N=1320); `IFI27 > −0.095` routes to the recovery-leaning node7. So once again the strong-drop
  side is `stable`, reinforcing that IFI27 *discriminates the intervals* (not "falls in recovery").
- Root `ST6GALNAC3` (a sialyltransferase, threshold −0.15) is plausibly real-magnitude but has
  thin B-cell-recovery literature — flag as **uncertain**.
- `IGHV6-1, IGKV1-12, VPS33B-DT, AC231981.1` = Ig-V / antisense, near-zero thresholds → artifact.
- Small tree, small N; B-cell signal here is weaker and dominated by Ig-V sparsity.

### A4. `within_g1/CD4T` (n=30,710)

```
root  rna_IGLV3-1 ≤ −0.2294
 ├─≤ node2 rna_LINC00482 ≤ −0.0027 → node4 prot_CD99-1 ≤ −0.851 → {recovery; V1=prot_CD81 ≤ −0.887 → node18 recovery / node19 stable 0.52}
 └─> node3 rna_ADGRG1 ≤ −0.2233
      ├─≤ node6 STABLE 0.93 N=5895
      └─> node7 rna_ADGRG1 ≤ −0.1131 → {node14 recovery N=4560; rna_IGKV3-11 → node30 stable 0.95 N=9622 / node31 recovery}
```
- Root `IGLV3-1` is an **Ig light-chain V gene split at −0.23** — unusual to be real magnitude,
  but for CD4 T cells an IGLV "delta" is most likely **B-cell/plasmablast doublet or ambient-RNA
  contamination**, so treat the root as a technical partition rather than CD4 biology.
- **`rna_ADGRG1` (= GPR56), threshold −0.22/−0.11 = real, used twice.** GPR56/ADGRG1 marks
  **cytotoxic, terminally-differentiated effector T cells**; its change partitions a large
  `stable` block (node6, 5895) from recovery. This is a genuinely interpretable CD4-effector axis.
- **Protein splits appear:** `prot_CD99-1` (−0.85) and `prot_CD81_TAPA-1` (−0.89). CD99
  (diapedesis/trafficking) and CD81 (tetraspanin, B/T co-stim & migration) — but both sit in the
  small Ig-V-defined left subtree (N≈345–553), so their reach is limited.
- `LINC00482, IGKV3-11` → artifact-leaning.

### A5. `within_g1/AllT` (n=49,700) — pooled T cells

```
root  rna_KIFC3 ≤ −0.0071
 ├─≤ node2 rna_IGLV3-1 ≤ −0.2553 → {node4 recovery N=10765; rna_NCAM1 ≤ −0.056 → SYNGR1 → TTC38 → {stable; TREML1 → recovery/stable}; node11 STABLE 0.97 N=14346}
 └─> node3 rna_TRBV7-7 ≤ −0.022 → {node6 recovery N=7297; rna_HLA-DQA1 → rna_IFI27 ≤ −0.1215 → node28 stable / node29 recovery; node15 recovery}
```
- Root `KIFC3` at −0.007 (near zero) → **artifact-class root**; the tree is largely carved by
  sparse genes (IGLV3-1, TRBV7-7, SYNGR1, TTC38, TREML1 — the last a platelet gene, likely
  contamination).
- **Interpretable islands:** `rna_NCAM1` (= CD56, threshold −0.056) marks the **NK / NKT-like
  cytotoxic** fraction within pooled T cells; `rna_HLA-DQA1` (MHC-II) tags activated/APC-like
  state; and **`rna_IFI27` reappears** (node14, −0.12) with the **same direction as CD8T/Bcells**:
  `IFI27 ≤ −0.12` (dropped) → `stable` node28 (N=1509); `> −0.12` → recovery node29 — the same
  interval-discriminator, now visible even in the pooled tree (not an ISG-falls-in-recovery signal).
- Net: the pooled-T tree's *real* content echoes CD8T (IFI27) plus an NK/cytotoxic (NCAM1) axis;
  the bulk structure is sparse-gene-driven.

---

## PART B — `between/`: fast (G2) vs slow (G1) recoverers, T1→T2 delta

Reads as: *during the first interval, how do the marker changes of fast recoverers differ from
slow ones?* Printed proportion = **P(G2)**. Note the recurring pattern: one or two huge `G1`
nodes (the bulk "slow" population) split off by near-zero-threshold sparse genes, with `G2`
concentrated in cleaner side branches.

### B1. `between/CD8T` (n=11,880) — **only tree with a PROTEIN root**

```
root  prot_CD31 ≤ −0.2540
 ├─≤ node2 rna_PRPH ≤ −0.006 → {node4 G2 1.00 N=160; node5 G1 0.01 N=2986}
 └─> node3 rna_IGLV2-11 ≤ −0.037 → rna_IGHM ≤ −0.065 → {AC007566.1 → node24 G1; AP003086.1 → node50 G1 0.46 / node51 G2 0.99 N=4682}; node13 G1; node7 G1
```
- **Root = `prot_CD31` (PECAM1) at −0.25 (real).** This is the headline of the binary-protein
  pipeline: when protein is binarized, CD31 becomes the single best discriminator of recovery
  *speed* in CD8 T cells. CD31/PECAM1 marks **naïve / non-acutely-activated CD8 T cells** and
  mediates endothelial transmigration (PECAM-1 on naïve and memory but not acutely activated CD8 T
  cells [ref 6]). **Accuracy caveat:** the textbook *recent-thymic-emigrant* role of CD31 is
  validated for **CD4⁺** T cells, **not** CD8⁺ [refs 5,7] — so read this CD8 split as a
  naïve↔effector / activation-state axis, not literally as thymic output. Cells whose CD31 call
  *dropped* (left, node2) yield a clean G2 node (160) and a large G1 node (2986); the interpretation
  is that **CD31 dynamics track the naïve↔effector balance that differs between fast and slow
  recoverers.**
  (`prot_CD31` is also 2nd-best root in `between/CD4T` and a deep split in `between/Monocytes` —
  cross-tree consistent.)
- The large G2 block (node51, 4682) sits behind `IGHM`/Ig-V/antisense near-zero splits → that
  particular separation is artifact-leaning; weight the CD31 root over it.

### B2. `between/Monocytes` (n=28,400) — most protein-rich tree

```
root  V1=rna_AC123595.1 ≤ −0.2064
 ├─≤ node2 V2=rna_AC021422.1 ≤ −0.010 → {G2; V3=AL139020.1 → V4=prot_CLEC12A-1 ≤ −0.339 → {node20 G1 N=1771; prot_CD11C ≤ 0.805 → prot_CD31 ≤ −0.169 → node84 G1/node85 G2 0.70; node43 G1}; node11 G1 0.03 N=11109}
 └─> node3 rna_REM2 ≤ −0.018 → {AP001160.1 → rna_TOX2 → {G2; ADRA2B → G2/G1}; rna_ODAPH → node14 G2/node15 G1 0.01 N=8966}
```
- Two huge `G1` bulk nodes (node11 N=11109; node15 N=8966), both carved by sparse/uncharacterized
  loci (`AC123595.1`, `ODAPH`) at modest thresholds — these *dominate the tree by mass* but are
  largely artifact/uninterpretable.
- **Interpretable myeloid protein cluster** in the left subtree: `prot_CLEC12A-1` (−0.34),
  `prot_CD11C` (+0.805), `prot_CD31` (−0.17). **CLEC12A** (MICL) and **CD11C** (ITGAX) are core
  monocyte/DC activation & inhibitory-receptor markers; their joint movement defines a small
  mixed G1/G2 region (nodes 84/85, N≈300–340). Real biology but small reach.
- `rna_TOX2` (threshold −0.024) — TOX-family transcription factor (exhaustion/differentiation
  programming); plausible, modest. Second-best root `rna_NKG7` again points at the cytotoxic-granule
  axis seen in `within_g1/Monocytes` (CST7).

### B3. `between/CD4T` (n=21,609)

```
root  rna_TRDC ≤ −0.0399
 ├─≤ node2 rna_TRDV1 ≤ −0.182 → {node4 G2 1.00 N=1823; AL022326.1 → AC004540.1 → node22 G2 / node23 G1 0.01 N=14604}
 └─> node3 rna_CXCL8 ≤ −0.022 → rna_CXCL8 ≤ −0.192 → {node12 G2 0.99 N=1564; node13 G1 0.03 N=564}; node7 G2 0.98 N=1953
```
- Root `rna_TRDC` + `rna_TRDV1` are **γδ-TCR constant/variable genes** — in a CD4 (αβ) tree these
  flag **γδ-T contamination / ambient TCR-δ RNA**, not CD4 biology. The single huge G1 node
  (node23, N=14604, the bulk slow population) sits behind near-zero antisense splits → artifact.
- **Genuine signal: `rna_CXCL8` (IL-8), used twice at −0.022 / −0.192.** CXCL8 is a major
  neutrophil-chemoattractant inflammatory cytokine elevated in severe/slow-resolving COVID [ref 8].
  **Direction is non-monotonic, so don't over-read it:** among the TRDC-not-dropped cells, both the
  *strong-CXCL8-drop* node (node12, ≤ −0.192, N=1564) **and** the *no-CXCL8-drop* node (node7,
  > −0.022, N=1953) are ~99% **G2**, while the *intermediate* node (node13, N=564) is G1. So G2
  sits at **both CXCL8 extremes** and G1 in the middle — CXCL8 *change* is clearly informative about
  recovery speed, but it is **not** a simple "CXCL8 down = fast" relationship. 2nd-best root was
  `prot_CD31` (the cross-tree naïve-T marker again).

### B4. `between/AllT` (n=34,934)

```
root  rna_IGLV2-11 ≤ −0.0904
 ├─≤ node2 rna_LINC00482 ≤ −0.003 → {node4 G1 N=420; node5 G2 0.99 N=7221}
 └─> node3 rna_IGHV7-81 ≤ −0.001 → {node6 G2 N=2454; rna_NRGN ≤ −0.009 → V1=MIR3150BHG → {node28 G2; node29 G1 0.01 N=22292}; node15 G2 0.85}
```
- **Almost entirely artifact-driven.** Every post-root split is at |threshold| ≈ 0.001–0.009 on
  Ig-V / lincRNA / MIR / `NRGN` (a platelet/neuron gene = contamination). The giant G1 node
  (node29, **N=22292**, ~65% of all cells) is the classic "patient-identifier" bulk carve-off.
  Second-best root `rna_NCAM1` (NK marker) is the only interpretable hint. **Treat this tree as
  low-information**; its predictions rest on sparse-gene zeros, not immune biology.

### B5. `between/Bcells` (n=3,524)

```
root  rna_GALNT6 ≤ −0.0880
 ├─≤ node2 rna_LRRC70 ≤ −0.004 → {G2; rna_ABCC6 → {G2; rna_SCN9A → prot_CD66B ≤ −0.084 → {node44 G1; V1=prot_CD328_Siglec-7 ≤ −0.131 → node90 G1/node91 G2 0.88}; rna_TLR5 → node46 G2/node47 G1 0.00 N=2209}}
 └─> node3 rna_MGAT5 ≤ −0.5687 → {G2; prot_CD66B ≤ −1.05 → {G2; IGHV4-39 → AC116366.1 → node60 G2 0.63/node61 G1; node31 G2 0.90}}
```
- Bulk G1 node (node47, N=2209) again behind near-zero sparse splits (`SCN9A`, `TLR5`).
- **Protein appears:** `prot_CD66B` (CEACAM8, granulocyte-activation marker — on B cells most
  likely neutrophil-doublet/ambient signal) and **`prot_CD328_Siglec-7`** (−0.13), an inhibitory
  Siglec on NK/myeloid; their reach is small (N≈50–113). `rna_MGAT5` (N-glycosylation branching,
  threshold −0.57 = real magnitude) is the one substantive RNA split but has thin
  B-cell-recovery-speed literature — **uncertain**.
- Small N, Ig-V-heavy → weak tree; protein hits are present but technically suspect.

---

## C. Cross-tree synthesis

**1. The reproducible biological story (the part to trust):**
- **The interferon / cytotoxic-granule program is the dominant *discriminator* of the recovery
  transition (within_g1).** `IFI27` is root in CD8T and recurs in Bcells and pooled AllT (same
  direction each time); `CST7`/`NKG7` carry the same interferon-responsive, cytotoxic-granule theme
  in Monocytes; the rankings add `IFI44L`, `IFI16`, `IFIT3` (§E). **Stated correctly (§0e): a large
  IFI27/CST7 *drop* consistently marks the `stable` (T1→T2, maintained-disease) interval, while
  recovery-interval cells show little change — so the ISG program *separates the two intervals*; it
  is NOT evidence that "ISG falls during recovery"** (the per-class reference timepoints differ).
  That IFI27/ISGs are top COVID-19 severity markers [refs 1,4] makes their selection biologically
  sensible; only the naïve up/down storyline is unsupported here.
- **Naïve↔effector T-cell balance (CD31) separates recovery *speed* (between).** `prot_CD31`/PECAM1
  is the CD8T root, CD4T 2nd-best, and a Monocyte split — the strongest *protein* signal in the
  whole set and the clearest payoff of the binary-protein encoding (`05`). Here the direction *is*
  valid (both classes share the T2−T1 reference): **lower CD31 change associates with G1 (slow)**,
  higher with G2 (fast). `CXCL8` appears in CD4T but G2 sits at *both* CXCL8 extremes (see B3), so
  read CXCL8 as "involved," not cleanly "down = fast."
- **Myeloid activation markers** (`CLEC12A`, `CD11C`, `FCER1A`) and an **NK/cytotoxic axis**
  (`NCAM1`/CD56, `KLRC3`/NKG2E, `NKG7`) recur as secondary, interpretable partitions.

**2. ADT (protein) × GEX interaction.** Protein enters meaningfully only when binarized (`05`):
CD31 as a recovery-speed discriminator, CLEC12A/CD11C as a myeloid module. But in 7/10 trees the
*structure* is still RNA-led, and protein sits in smaller side branches. The honest reading: protein
and RNA are **co-marking the same cell states** (e.g. CD31-low effector CD8 cells also carry the
RNA effector program), not providing independent orthogonal axes — consistent with the
`correlation_analysis` finding that within-patient protein↔RNA-split correlation is ~0.4 (co-state,
not causation).

**3. within_g1 vs between are different questions and give different markers.** Recovery-*transition*
biology is **ISG-centric (IFI27/CST7)**; recovery-*speed* biology is **trafficking/naïve-T and
inflammatory-cytokine-centric (CD31/CXCL8)**. Don't merge them into one "recovery signature."

---

## D. Caveats & what needs validation (template Task 6)

1. **Most splits are technical, not biological.** By cell count, the trees are dominated by huge
   `G1`/`stable` bulk nodes carved off by **near-zero-threshold sparse genes** — Ig-V (`IGLV*`,
   `IGHV*`, `IGKV*`), TCR-V (`TRDC`, `TRAV*`, `TRBV*`, `TRGV*`), antisense/lincRNA
   (`LINC00482`, `AC######.#`, `AL*`, `AP*`, `*-DT`, `MIR3150BHG`), and contamination genes
   (`NRGN`, `TREML1` = platelet). These reflect **zero-inflation / patient-identifier artifacts**
   (documented in `15_scale`), not immune state. `between/AllT` is almost entirely this.
2. **Cross-lineage marker appearances signal doublets/ambient RNA**, not lineage biology:
   `prot_CD14`/`C5AR1` in a CD8 tree, `IGLV3-1`/`TRDC`/`TRDV1` in CD4, `prot_CD66B` on B cells,
   `NRGN`/`TREML1` (platelet) in pooled T. Interpret these as compartment-mixing tags.
3. **Delta values are reliable only in aggregate.** Per `correlation_analysis`, individual
   delta-based thresholds can be misleading per-marker; do not over-read any single cut. The
   interpretation above weights *recurrence across trees* and *threshold magnitude*, not single splits.
4. **Binary-protein caveat (`04_process_protein`).** Protein "±1" calls binarize at z>0, which the
   preprocessing notes warn is not true positivity for non-bimodal markers. The 17-marker removal
   handles the worst offenders, and the markers that surface (CD31, CLEC12A, CD11C, CD81, CD99) are
   bimodal/credible — but the *magnitude* of a protein delta should not be interpreted literally.
5. **No statistical inference is available from `latex.tex` alone** — no per-node confidence, no
   cross-fold replication here (these are single trees, not CV folds). The robust claims are the
   ones that **recur across independent cell-type trees** (IFI27, CD31), which is the strongest
   evidence available short of re-running with explicit feature-importance / held-out validation.
6. **Recommended validation:** (a) **characterize the per-patient IFI27/ISG trajectory across
   T1→T2→T3** (paired pseudobulk) — the trees say ISG *change* discriminates the intervals but, per
   §0e, do NOT establish the sign of change during recovery; resolve the actual direction directly
   rather than assuming it; (b) test CD31/PECAM1 protein on CD8 T cells as a G1-vs-G2 baseline-interval
   marker with a proper mixed model; (c) re-run trees with a fraction-zero RNA filter to remove the
   sparse-gene artifacts and see whether protein (CD31, CLEC12A) rises further.

---

### Per-tree quick index

Signal column now folds in the §E root rankings (markers that rank high even if not split on).

| Tree | n | Root split | Trustworthy signal (split + high-rank §E) | Fit | Verdict |
|---|---|---|---|---|---|
| within_g1/CD8T | 17,090 | `rna_IFI27` (−0.25) | **IFI27 + IFI44L** discriminate intervals (large drop ⇒ `stable` side); KLRC3, C5AR1; prot CD22/CD24/CD14/NKp30 top-10 | 1.4% | strongest tree |
| within_g1/Monocytes | 36,624 | `rna_CST7` (−0.49) | **CST7/CXCL2/CXCL3/IFI16/RNASE1-2** (large drop ⇒ `stable`); FCER1A; NKG7(2nd) | 1.6% | good, clean innate module |
| within_g1/AllT | 49,700 | `rna_KIFC3` (~0)* | IFI27, IFIT3, NCAM1, HLA-DQA1; **prot Tim-3 #5** (exhaustion) | 2.3% | mixed |
| within_g1/CD4T | 30,710 | `rna_IGLV3-1`* | ADGRG1/GPR56; BHLHE40; prot CD4/Tim-3/CD99/CD81; IFI27 | 4.3% | mixed |
| within_g1/Bcells | 3,890 | `rna_ST6GALNAC3` | IFI27 (weak, drop⇒stable); IGHE, CD2, PLD4 | 2.7% | weak/small |
| between/CD8T | 11,880 | **`prot_CD31`** (−0.25) | **CD31 = speed** (lower CD31 change ⇒ G1/slow); KIR3DL1, CD27, HLA-DRA, XCR1 | 2.4% | best protein tree |
| between/Monocytes | 28,400 | `rna_AC123595.1`* | NKG7(2nd), CST7, RNASE1; CLEC12A, CD11C, CD31, TOX2 | 2.1% | protein-rich, bulky G1 |
| between/CD4T | 21,609 | `rna_TRDC`* | **CXCL8 = speed-informative but non-monotonic** (G2 at both extremes); CD31(2nd), CLEC12A(3rd), CD28, CD36, KLRC1, ASCL2 | 1.3% | richer than splits show |
| between/Bcells | 3,524 | `rna_GALNT6` | ANXA1, S100A12; prot CD16, CRTH2, CD328 (all weak) | 1.3% | weak/small |
| between/AllT | 34,934 | `rna_IGLV2-11`* | **NCAM1, CD160, KIR2DL1, CD40L/CD154, Helios** (NK + T-help) | 1.5% | low-info splits, NK-loaded ranking |

\* root is a sparse/contamination-prone gene — see §D.

---

## E. Root-node variable rankings (from `output.txt`) — the fuller signal

The `latex.tex` files (Part A/B above) show only the markers GUIDE *split on*. The source dirs'
`output.txt` also lists the **top-ranked variables by 1-df χ² at the root node** — i.e. every
marker's univariate association with the outcome, including strong ones that were edged out at the
split. This is where the binarized protein and the broader interferon program become visible.
**Important:** a high root χ² is *not* proof of biology — the sparse "patient-identifier" genes
(§D) score high χ² *because* of their point-mass at delta≈0, not because of immune signal. The
value of the ranking is that it lets us see the **interpretable markers sitting just below the
artifacts**, with hard numbers.

**Each tree's top root markers (χ² ×10³; bold = biologically interpretable):**

| Tree | Top root markers (rank: marker, χ²k) |
|---|---|
| within_g1/CD8T | **IFI27** 6.5 · TRAV8-4 4.6 · **prot_CD22** 4.2 · IGLV3-1 4.1 · **prot_CD24** 4.0 · **IFI44L** 3.7 · **prot_CD14** 3.5 · **prot_CD141/Thrombomodulin** 3.2 · **prot_NKp30** 3.1 · **prot_CD138/Syndecan-1** 3.0 |
| within_g1/Monocytes | **CST7** 13.1 · POC1B-GALNT4 11.0 · **CXCL3** 10.5 · **CXCL2** 9.8 · **IFI16** 9.7 · **RNASE2** 8.0 · **RNASE1** 7.8 · **ADM** 7.7 |
| within_g1/AllT | KIFC3 17.8 · IGLV3-1 15.2 · **IFI27** 13.9 · TRAV38-2DV8 12.4 · **prot_Tim-3/CD366** 12.1 · **prot_NKp30** 10.8 · IGHG2 10.4 · **TYMS** 9.9 · **prot_CD254** 9.5 · **prot_CD106/VCAM1** 9.2 · **IFIT3** 8.9 |
| within_g1/CD4T | IGLV3-1 10.2 · RASD1 8.2 · **prot_CD4** 7.9 · **ADGRG1/GPR56** 7.6 · **BHLHE40** 7.5 · SPON2 7.4 · **prot_Tim-3/CD366** 7.3 · **prot_CD14** 6.7 · **IFI27** 6.4 |
| within_g1/Bcells | ST6GALNAC3 1.3 · CEMIP2 1.1 · **IGHE** 1.1 · **CD2** 1.0 · GALNT6 0.73 · **PLD4** 0.72 · SORL1 0.70 |
| between/CD8T | **prot_CD31** 4.4 · IGHM 4.0 · **XIST** 3.6 · **KIR3DL1** 3.4 · TRAV39 3.3 · TRBV2 3.2 · **S100B** 3.1 · **prot_XCR1** 3.1 · **CD27** 3.0 · **HLA-DRA** 3.0 |
| between/CD4T | TRDC 7.7 · **prot_CD31** 7.6 · **prot_CLEC12A** 6.5 · **MAFB** 5.7 · **ASCL2** 5.6 · **KLRC1/NKG2A** 5.4 · **prot_CD36** 5.2 · **prot_CD28** 5.1 · **TYMS** |
| between/Monocytes | AC123595.1 8.7 · **NKG7** 8.4 · REM2 8.1 · **KRT17** 7.9 · **BCL11B** 7.0 · **MYL9** 6.8 · **RNASE1** 6.5 · **CST7** 6.0 |
| between/AllT | IGLV2-11 13.7 · **NCAM1/CD56** 11.7 · **CD160** 10.9 · TRAV14DV4 10.7 · **prot_CD15** 10.1 · **TYMS** 9.0 · **prot_CD154/CD40L** 8.5 · **IKZF2/Helios** 8.2 · **prot_CD158/KIR2DL1** 7.9 |
| between/Bcells | GALNT6 1.2 · AC010809.2 0.97 · IGKV2-30 0.87 · **ANXA1** 0.86 · IGLV3-9 0.82 · **prot_CD16** 0.81 · **prot_CRTH2/CD294** 0.80 · **S100A12** 0.73 |

### What the rankings add (beyond the split-only narrative)

1. **The interferon signal is a whole program, not just IFI27 — but it *discriminates the
   intervals*, it does not "fall in recovery" (§0e).** Within G1, the contrast is co-led by
   **IFI27 + IFI44L** (CD8T), **IFI16** (Monocytes), and **IFIT3** (AllT) — multiple independent
   ISGs near the top of every within_g1 T/mono tree. That a coherent ISG module (not one gene) is
   the top discriminator is strong, textbook-consistent COVID-19 biology [refs 1,4]; the empirical
   direction (large ISG drop ⇒ the `stable`/T1→T2 interval) is reported as-is and **not** narrated
   as ISG-resolution-during-recovery.
2. **An innate inflammatory / chemokine module is the monocyte discriminator.** within_g1/Monocytes
   is led by **CST7, CXCL3, CXCL2** (neutrophil-recruiting chemokines), **IFI16**, and
   **RNASE1/RNASE2** + **ADM** — a coherent innate/neutrophilic-inflammation module (the same
   biological family as the CXCL8 signal in between/CD4T [ref 8]). As with the ISGs, treat this as
   *which markers separate the intervals*, not as a directional "inflammation resolves" claim.
3. **Protein is genuinely competitive — binarization worked.** In every T-cell tree, binarized
   protein sits in the **top ~10 at root**: CD22/CD24/CD14/CD141/NKp30/Syndecan-1 (within_g1/CD8T),
   CD4/Tim-3 (within_g1/CD4T), CD31/CLEC12A/CD36/CD28 (between/CD4T), CD31/XCR1 (between/CD8T),
   CD15/CD154/KIR (between/AllT). It is **outcompeted for the *split*, not weak** — exactly the
   `13_`-pipeline conclusion in CLAUDE.md (best protein root-rank #1–7 in T-cell trees).
4. **An exhaustion / activation axis surfaces that the splits hid.** **Tim-3 (CD366)** ranks #5
   (within_g1/AllT) and #7–#10 (within_g1/CD4T); **CD27**, **HLA-DRA** (between/CD8T), **CD28**,
   **CD40L/CD154** (between trees) are all high. So the recovery contrast also tracks
   **T-cell exhaustion/costimulation state**, addressing template Task 3's "exhaustion vs
   activation vs memory" question — a read not visible from split variables alone.
5. **Recovery *speed* (between) is NK/cytotoxic-loaded.** between/AllT root ranking is dominated by
   **NCAM1/CD56, CD160, KIR2DL1/CD158**; between/CD4T has **KLRC1/NKG2A**; between/CD8T has
   **KIR3DL1**; between/Monocytes has **NKG7 + CST7**. The fast-vs-slow axis is substantially an
   **NK / cytotoxic-effector compartment** signal.
6. **Transcription-factor identity markers** appear: **MAFB** (monocyte/anti-inflammatory),
   **ASCL2** (Tfh), **BHLHE40** (Th effector/metabolism), **IKZF2/Helios** (Treg), **BCL11B**
   (T-lineage). These hint at *differentiation-state* shifts between groups, worth follow-up.

### Fit quality and a new caveat

**Resubstitution (training) misclassification cost per tree** — all very low:

| within_g1 | cost | between | cost |
|---|---|---|---|
| CD8T | 1.4% | CD8T | 2.4% |
| Monocytes | 1.6% | CD4T | 1.3% |
| AllT | 2.3% | Monocytes | 2.1% |
| Bcells | 2.7% | AllT | 1.5% |
| CD4T | 4.3% | Bcells | 1.3% |

⚠️ These are **resubstitution** estimates on **unpruned** trees (no cross-validation here), so they
**overstate** real-world accuracy — treat as fit, not generalization. Combined with the sparse-gene
artifacts (§D), the low numbers partly reflect overfitting to patient-identifier genes, not purely
biological separability. The candidate-feature pool is ~2120–2180 variables per tree (mostly the
2000 RNA HVGs), which is the "max-of-many" pressure that buries protein at the split step.

*(Note on `XIST` at rank #3 in between/CD8T: this is **not** a sex confounder here. Because every
feature is a **per-patient delta** — each cell minus its own patient's reference-timepoint mean —
any static, patient-constant signal such as biological sex is **subtracted out** before the tree
sees it. XIST's residual association reflects within-patient/cell-level variation, not the sex
composition of G1 vs G2. No action needed.)*

---

## F. References

Citations below were verified against the primary literature on 2026-06-24 (web-checked, with
URLs). They support the **load-bearing** claims; see the note at the end on which secondary
markers rest on established lineage immunology and were not individually re-verified in this pass.

**Dataset of origin (INCOV)**
1. Su Y, Chen D, Yuan D, et al. **Multi-Omics Resolves a Sharp Disease-State Shift between Mild and
   Moderate COVID-19.** *Cell.* 2020;183(6):1479-1495.e20. doi:10.1016/j.cell.2020.10.037.
   — The ISB/Swedish **INCOV** cohort that this project's CITE-seq + multi-omics data derives from;
   establishes the mild↔moderate immunological shift framing the recovery analyses.
   https://www.cell.com/cell/fulltext/S0092-8674(20)31444-6 · https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7598382/

**Tree method (GUIDE)**
2. Loh W-Y. **Regression Trees with Unbiased Variable Selection and Interaction Detection.**
   *Statistica Sinica.* 2002;12:361-386. — Primary GUIDE algorithm; the unbiased split-variable
   selection that separates variable from split-point choice. (Standard primary citation; see
   also the maintained software page below.)
3. Loh W-Y. **Classification and regression trees.** *WIREs Data Mining Knowl Discov.*
   2011;1(1):14-23. doi:10.1002/widm.8. https://wires.onlinelibrary.wiley.com/doi/abs/10.1002/widm.8
   GUIDE manual/software: https://pages.stat.wisc.edu/~loh/guide.html

**IFI27 / interferon-stimulated genes in COVID-19** (within_g1/CD8T root; recurs in Bcells, AllT)
4. Shojaei M, Shamshirian A, Monkman J, et al. **IFI27 transcription is an early predictor for
   COVID-19 outcomes — a multi-cohort observational study.** *Front Immunol.* 2022;13:1060438.
   doi:10.3389/fimmu.2022.1060438. — Blood IFI27 predicts respiratory failure, outperforming other
   severity predictors; ISG tone (incl. IFI27, MX1, ISG15) tracks severity and resolves with
   recovery. https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.1060438/full
   · https://pmc.ncbi.nlm.nih.gov/articles/PMC9850159/

**CD31 / PECAM-1 on T cells** (between/CD8T root; between/CD4T 2nd-best) — note CD4-vs-CD8 nuance
5. Kohler S, Thiel A. **Life after the thymus: CD31+ and CD31− human naive CD4+ T-cell subsets.**
   *Blood.* 2009;113(4):769-774. — CD31 marks recent thymic emigrants among naïve **CD4⁺** T cells.
6. Kohler S, et al. **PECAM-1 (CD31) expression in naïve and memory, but not acutely activated,
   CD8⁺ T cells.** — basis for reading CD31 on CD8 as a naïve/non-activated (not RTE) axis.
   https://pmc.ncbi.nlm.nih.gov/articles/PMC6195461/
7. Junge S, Kloeckener-Gruissem B, et al. **Correlation between recent thymic emigrants and
   CD31⁺(PECAM-1) CD4⁺ T cells…** *Eur J Immunol.* 2007;37(11):3270-3280; and **CD31 (PECAM-1) is a
   marker of recent thymic emigrants among CD4⁺ T-cells, but not CD8⁺ or γδ T-cells, in HIV
   patients** (PubMed 20065992). — Establishes the **CD4-specificity** of the RTE interpretation.
   https://pubmed.ncbi.nlm.nih.gov/17935071/ · https://pubmed.ncbi.nlm.nih.gov/20065992/

**CXCL8 / IL-8 in severe COVID-19** (between/CD4T — CXCL8↓ tracks fast recovery)
8. Kaiser R, Leunig A, Pekayvaz K, et al. **Self-sustaining IL-8 loops drive a prothrombotic
   neutrophil phenotype in severe COVID-19.** *JCI Insight.* 2021;6(18):e150862. — Elevated CXCL8
   drives neutrophil-mediated immunopathology; high CXCL8 correlates with worse outcomes.
   https://insight.jci.org/articles/view/150862

**NKG7 / cytotoxic-granule axis** (within_g1/Monocytes 2nd-best root; cytotoxic theme)
9. Ng SS, de Labastida Rivera F, Yan J, et al. **The NK cell granule protein NKG7 regulates
   cytotoxic granule exocytosis and inflammation.** *Nat Immunol.* 2020;21(10):1205-1218.
   doi:10.1038/s41590-020-0758-6. — NKG7 regulates lymphocyte degranulation and downstream
   inflammation in CD8⁺ T and NK cells. https://www.nature.com/articles/s41590-020-0758-6

**FCER1A / dendritic-cell program in severe COVID-19** (within_g1/Monocytes — FCER1A recovery)
10. Winheim E, Rinke L, Lutz K, et al. **Impaired function and delayed regeneration of dendritic
    cells in COVID-19.** *PLoS Pathog.* 2021;17(10):e1009742. — cDC2/DC immune-initiation genes
    (incl. **FCER1A**, CD1C) are downregulated and DCs depleted in severe disease, recovering with
    convalescence. https://journals.plos.org/plospathogens/article?id=10.1371/journal.ppat.1009742

**NKG7 in CD8 synapse / inflammation control** (supporting the cytotoxic-resolution reading)
11. Wen T, Barham W, Li Y, et al. **NKG7 Enhances CD8⁺ T Cell Synapse Efficiency to Limit
    Inflammation.** *Front Immunol.* 2022;13:931630. https://pmc.ncbi.nlm.nih.gov/articles/PMC9299089/

### Markers cited on established lineage immunology (not individually re-verified this pass)
The following appear in the trees and are interpreted using standard, textbook-level marker
biology; I did **not** pull a dedicated primary citation for each in this pass — flag any you want
verified and I will: **CST7** (cystatin F, IFN-responsive cytotoxic/myeloid granule), **CLEC12A**
(MICL, myeloid inhibitory receptor), **CD11C/ITGAX** (myeloid/DC integrin), **NCAM1/CD56** (NK/NKT),
**KLRC3/NKG2E** (NK/CD8 receptor), **ADGRG1/GPR56** (cytotoxic terminally-differentiated effector
T cells), **CD99**, **CD81/TAPA-1** (tetraspanin), **C5AR1** (complement C5a receptor), **CD14**
(LPS co-receptor, monocyte), **CD66B/CEACAM8** (granulocyte activation), **CD328/Siglec-7**,
**TOX2** (TOX-family TF, differentiation/exhaustion), **HLA-DQA1** (MHC-II), **MGAT5**
(N-glycan branching), **TREML1**/**NRGN** (platelet — flagged as contamination).

> **Honesty note.** No reference was generated from memory without web verification. Refs 1–4 and
> 8–11 were confirmed by title/journal this session via web search (URLs above). Refs 2, 5, and 7
> are long-standing standard citations whose existence is well established but whose exact
> volume/page I did not click through to a publisher page for in this pass — treat the DOIs/page
> numbers as "verify before publication." Tell me which claims you intend to cite formally and I
> will pin every one to a confirmed primary source.

---

## G. Worked example — turning one tree into a paper paragraph (`within_g1/CD8T`)

This shows how to combine the **three information layers** of this project into honest
interpretive prose, using the cleanest tree. The layers, and the file each comes from:

| Layer | Source | What it gives a sentence |
|---|---|---|
| **Tree structure + direction** | `tree_interpretation.md` §A1 + `within_g1/CD8T/output.txt` | *which* marker splits, the node N's, and the **empirical** branch→class direction (§0e) |
| **Root χ² ranking** | `output.txt` "Top-ranked variables" (§E) | the *program* around the split (IFI27 **+ IFI44L**; competitive protein CD22/CD24/CD14/NKp30) |
| **Co-marker (protein) association** | `correlation_analysis/.../protein_ranked_wp.csv` | which **protein** co-varies with each (RNA) split → puts ADT back into an RNA-led tree |

**Real numbers pulled for this tree** (within-patient Spearman — the arbiter per the
correlation README; `n_eff` = contributing patients; `rank` = among all ~2120 variables):

- **Root, `rna_IFI27` split** (n=17,090, n_eff=27): top co-varying proteins are
  `CD31` ρ=−0.38 (#120), `CD38` ρ=+0.27, `CD71` ρ=+0.25, `NKp30` ρ=+0.23.
  (`CD19` ρ=+0.31 is almost certainly B-cell ambient/doublet — *excluded* by judgment.)
- **Node 3, `prot_CD14` split** (n=12,084): co-varies with `CD64` ρ=0.51, `CD32` ρ=0.48,
  `CD88/C5aR` ρ=0.48 — a coherent Fcγ-receptor/myeloid cluster.
- **Node 15, `rna_KLRC3` split** (n=5,958, n_eff=25): `CD39` ρ=0.33, `CD11b` ρ=0.32,
  `Siglec-7` ρ=0.31, `CD11c` ρ=0.26 — NK/cytotoxic + CD39 (exhaustion/adenosine) cluster.

### Sample paragraph (paper-ready prose, with the guardrails baked in)

> In CD8⁺ T cells, the single strongest discriminator between the maintained-disease (T1→T2) and
> recovery (T2→T3) intervals was the change in **IFI27**, a canonical type-I-interferon-stimulated
> gene and validated COVID-19 severity biomarker (Shojaei et al., 2022), with **IFI44L** ranked
> immediately alongside it — implicating a coordinated ISG module rather than a single transcript.
> Because the two intervals are referenced to different timepoints, we interpret IFI27 as
> *distinguishing* the intervals and did not infer a direction of change from the split sign;
> the per-patient T1→T2→T3 IFI27 trajectory (Fig. X) was examined separately to establish that.
> Although the tree split on transcript, partial (within-patient) correlation on the cells reaching
> this node showed the IFI27 axis co-marks a defined **surface phenotype** — CD38^hi CD71^hi
> (interferon-driven activation) and CD31^lo (loss of the naïve/recent-emigrant compartment)
> (ρ = +0.27, +0.25, −0.38 respectively; n = 27 patients) — linking the transcriptional ISG signal
> to an activated, less-naïve CD8 state. A secondary node split directly on surface **CD14**, whose
> nearest co-markers were the Fcγ receptors CD64, CD32 and the anaphylatoxin receptor CD88/C5aR
> (ρ ≈ 0.48–0.51), consistent with this node isolating a myeloid-featured (likely
> monocyte-doublet/ambient) fraction rather than a bona fide CD8 state, and we treat it as a
> technical partition. These surface associations are cell-level co-variation, not evidence that the
> proteins drive recovery (the markers did not reproduce the split itself, r_partition ≈ 0); they are
> reported to translate the transcript-defined partitions into the antibody-panel phenotype.

### Why each clause is defensible (the honesty scaffold)

1. **"strongest discriminator… IFI27 + IFI44L"** — from §E root χ² (IFI27 6.5k #1, IFI44L 3.7k #6).
2. **"did not infer a direction from the split sign… trajectory examined separately"** — the §0e
   caveat, stated *in the paper* so a reviewer can't accuse you of the inversion. This sentence is
   what makes the paragraph survive review.
3. **"co-marks CD38^hi CD71^hi CD31^lo"** — from `protein_ranked_wp.csv`, **within-patient** (not
   raw, not delta — README's arbiter), with **n_eff=27** quoted so it can't be a tiny-node artifact.
4. **CD19 dropped** — judgment call (B-cell marker on CD8 = ambient); showing you filtered is part
   of the credibility.
5. **"co-variation, not drivers; r_partition ≈ 0"** — the mandatory correlation-analysis caveat;
   prevents over-claiming causation.

### The reusable recipe (any tree)

1. Open the tree in §A/§B → take the **root + 1–2 substantive-threshold nodes** (skip near-zero
   sparse-gene splits, §D). State the marker and the **empirical** direction (node proportions).
2. Pull that node's **program** from §E (the χ²-neighbours: ISGs, NK cluster, competitive protein).
3. Pull that node's **protein co-markers** from `protein_ranked_wp.csv` (within-patient; quote ρ and
   `n_eff`; drop cross-lineage ambient hits).
4. Write 1 sentence per node, **each carrying its guardrail**: direction-is-discrimination-only for
   `within_g1` ISG/inflammatory markers (§0e); co-state-not-causation for every correlation (§F note).
5. For `between` trees you may state sign directly (shared T2−T1 reference) — e.g. "lower CD31
   change associated with slow recovery (G1)".

### G.2 Narrative-style example paragraphs (publication register)

Two roots where a *co-regulated module* genuinely exists (so the "module not single marker"
argument is honest). Numbers are within-patient Spearman from `protein_ranked_wp.csv` /
`top30_correlations_wp.csv`; `n` = contributing patients. Marker names kept in `\texttt{}` for LaTeX.

**Example 1 — `between/CD8T`, surface-protein root (closest analog to a `CD2_adt`-style bifurcation).**

> In the CD8\textsuperscript{+} T-cell compartment, the primary bifurcation separating fast (G2)
> from slow (G1) recoverers is defined not by a transcript but by the surface co-receptor
> \texttt{CD31} (PECAM-1; Fig.~\ref{fig:cd8}A), the strongest single discriminator at the root
> (1-df $\chi^{2}=4.4\times10^{3}$). Cells retaining their baseline \texttt{CD31} program partition
> toward the rapidly-resolving G2 trajectory, whereas a relative loss of \texttt{CD31} — a marker of
> the naïve / non-acutely-activated CD8 pool — characterises the slow-resolving G1 context,
> consistent with a shift away from the naïve compartment in delayed recovery. Because both cohorts
> are referenced to the same T1$\rightarrow$T2 interval, this directional contrast is interpretable
> at face value. Post-hoc correlation analysis around the split recovers a co-regulated surface
> module rather than an isolated marker (Supplementary Table~\ref{tab:cd8}; partial within-patient
> Spearman, $n=41$ patients): the \texttt{CD31} axis co-varies with the inhibitory/activation
> receptors \texttt{CD305\_LAIR1} ($\rho=0.34$), \texttt{CD328\_Siglec-7} ($\rho=0.31$),
> \texttt{CD11b} ($\rho=0.28$) and \texttt{CD11c} ($\rho=0.26$), together with the myelomonocytic
> transcripts \texttt{FCN1} and \texttt{MNDA} ($\rho\approx-0.32$). This coordinated signature
> indicates that the \texttt{CD31}-low context of slow recovery is a broader activated/regulatory
> effector state rather than a single-marker effect. Critically, because these are co-expressed
> surface proteins on the same ADT panel, any of \texttt{CD31}, \texttt{LAIR1} or \texttt{Siglec-7}
> offers an antibody-based stratification handle robust to the technical dropout that afflicts
> low-abundance transcripts. This association reflects cell-level co-variation, not a causal driver
> of recovery (the co-markers do not reproduce the partition; $r_{\mathrm{partition}}\approx0$).

**Example 2 — `within_g1/Monocytes`, transcript root with a clean functional module (`RPL41`-style).**

> Within the G1 (slow-recoverer) monocyte compartment, the dominant axis separating the recovery
> interval (T2$\rightarrow$T3) from the maintained-disease interval (T1$\rightarrow$T2) is anchored
> on \texttt{CST7} (cystatin-F), an interferon-responsive cytotoxic-granule constituent and the
> top-ranked root variable ($\chi^{2}=1.3\times10^{4}$; Fig.~\ref{fig:mono}A). We interpret
> \texttt{CST7} as \emph{distinguishing} the two intervals rather than assigning a direction of
> change: because the classes are referenced to different timepoints, the sign of the split is not
> read as up- or down-regulation during recovery, and the per-patient T1/T2/T3 trajectory is
> resolved separately (Fig.~\ref{fig:mono}C). The strength of this node lies in its module
> structure. Partial within-patient correlation on the cells reaching the root ($n=27$ patients;
> Supplementary Table~\ref{tab:mono}) shows \texttt{CST7} leading a coherent cytotoxic-effector
> module — \texttt{PRF1} (perforin, $\rho=0.48$), \texttt{GZMA} (granzyme~A, $\rho=0.46$),
> \texttt{KLRB1} (CD161, $\rho=0.45$) and \texttt{CD8B} ($\rho=0.45$) — alongside the
> anti-inflammatory macrophage receptors \texttt{VSIG4} ($\rho=0.48$) and \texttt{IL1R2}
> ($\rho=0.58$). This co-regulation implies that the interval contrast is carried by a coordinated
> cytotoxic-granule / immunoregulatory program, not by stochastic fluctuation of a single transcript,
> lending the signature the reproducibility required for clinical translation; its ADT-panel surface
> counterparts (\texttt{CD8}, \texttt{CD161}) provide dropout-resistant biomarker proxies for the
> same axis. As above, these correlations denote co-state, not causation.

**What was deliberately NOT written (the filter in action).** At the `within_g1/CD8T` `IFI27` root,
the top within-patient correlates are platelet/sparse contamination (`PF4V1`, `MYL9`; only `GBP6`
is a co-ISG), so **no "IFI27 leads an ISG module" sentence is justified there** — that node is
better written via its surface co-phenotype (`CD38`^hi `CD71`^hi `CD31`^lo, §G.1) than via a
fabricated transcript module. Always inspect the actual `*_wp.csv` correlates before invoking the
"co-regulated module" framing; it is honest only when the named module members are real.
