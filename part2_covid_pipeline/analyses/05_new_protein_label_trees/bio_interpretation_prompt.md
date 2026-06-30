# Biological Interpretation Prompt
# Target: 05_new_protein_label_trees/tree/{between,within_g1}/{cell_type}/

## How to Fill This Prompt

For each of the 10 trees, extract the following from the tree directory and paste into
the corresponding placeholders below:

**From `latex.tex`** — copy the full file content (tree structure + split variable legend
at the bottom, e.g. "V1 = prot_CD328_Siglec-7")

**From `output.txt`** — copy two sections:
  1. The "Top-ranked variables" block (lines starting with a rank number and chi-squared
     value, typically 15–20 lines)
  2. The terminal node summaries: for each node labeled "Terminal node", copy its
     Class/Number/Posterior table

These two files contain everything needed. There is no regressor file — these are
pure classification trees (not logistic regression trees).

After filling all placeholders, submit the entire prompt to an LLM.

---

You are an expert immunologist specializing in COVID-19 pathophysiology and single-cell
CITE-seq analysis. I will provide 10 GUIDE classification trees built from PBMC CITE-seq
data. Please produce a single structured biological interpretation document as specified
in the Output Format section at the end.

---

## Study Design

**Cohort**: 41 COVID-19 patients profiled by CITE-seq (simultaneous ADT surface proteomics
+ RNA-seq) at three timepoints:
- T1 = baseline (all patients Moderate, WHO 3–5)
- T2 = acute/intermediate
- T3 = convalescent

**Patient groups**:
- **G1** (n=27): Moderate → Moderate → Mild (slow recoverers — still Moderate at T2)
- **G2** (n=14): Moderate → Mild → Mild (fast recoverers — already Mild by T2)

**Features**: All features are **per-patient delta values** (cell expression − patient's
own reference-timepoint mean, computed within each cell type). A positive delta means
the feature increased relative to the reference; a negative delta means it decreased.
- `prot_*` : binary ADT protein label (−1 or +1 per cell), then delta vs reference mean
- `rna_*`  : arcsinh-normalized RNA expression, delta vs reference mean

**Tree model**: GUIDE unpruned classification tree (estimated priors, univariate splits,
minimum node size 50). At each split node, a cell goes left if the condition is satisfied
(≤ threshold). Terminal nodes show predicted class and class proportions.

---

## Analysis A — "between": G1 vs G2 at T2

**Cells**: T2 cells from G1 and G2 patients.
**Feature reference**: delta = cell(T2) − patient mean over T1 cells (within cell type).
**Y**: `G1` (still Moderate at T2) vs `G2` (already Mild at T2).
**Question**: Which T1→T2 molecular changes distinguish fast from slow recoverers?

## Analysis B — "within_g1": stable vs recovery (G1 only)

**Cells**: G1 patients only, two intervals compared:

| Label    | Cells | Feature                              | Biological meaning                    |
|----------|-------|--------------------------------------|---------------------------------------|
| stable   | T2    | delta = cell(T2) − patient mean(T1)  | Change during maintained Moderate phase |
| recovery | T3    | delta = cell(T3) − patient mean(T2)  | Change during recovery to Mild         |

**Y**: `stable` vs `recovery`.
**Question**: Which molecular changes are specific to the T2→T3 recovery transition,
vs the T1→T2 stable-Moderate period?

---

## Tree Data

### A1. between / Bcells

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root** (from `output.txt`, "Top-ranked variables" block):
```
[PASTE top-ranked variables]
```

**Terminal node class counts** (from `output.txt`, terminal node Class/Number/Posterior tables):
```
[PASTE terminal node summaries]
```

---

### A2. between / CD4T

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root**:
```
[PASTE top-ranked variables]
```

**Terminal node class counts**:
```
[PASTE terminal node summaries]
```

---

### A3. between / CD8T

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root**:
```
[PASTE top-ranked variables]
```

**Terminal node class counts**:
```
[PASTE terminal node summaries]
```

---

### A4. between / Monocytes

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root**:
```
[PASTE top-ranked variables]
```

**Terminal node class counts**:
```
[PASTE terminal node summaries]
```

---

### A5. between / AllT

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root**:
```
[PASTE top-ranked variables]
```

**Terminal node class counts**:
```
[PASTE terminal node summaries]
```

---

### B1. within_g1 / Bcells

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root**:
```
[PASTE top-ranked variables]
```

**Terminal node class counts**:
```
[PASTE terminal node summaries]
```

---

### B2. within_g1 / CD4T

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root**:
```
[PASTE top-ranked variables]
```

**Terminal node class counts**:
```
[PASTE terminal node summaries]
```

---

### B3. within_g1 / CD8T

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root**:
```
[PASTE top-ranked variables]
```

**Terminal node class counts**:
```
[PASTE terminal node summaries]
```

---

### B4. within_g1 / Monocytes

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root**:
```
[PASTE top-ranked variables]
```

**Terminal node class counts**:
```
[PASTE terminal node summaries]
```

---

### B5. within_g1 / AllT

**Tree structure** (from `latex.tex`):
```
[PASTE latex.tex]
```

**Top-ranked variables at root**:
```
[PASTE top-ranked variables]
```

**Terminal node class counts**:
```
[PASTE terminal node summaries]
```

---

## Citation Requirements

Every factual claim about a molecule's function, cell state, or COVID-19 immune mechanism
must be supported by a specific literature citation:

> [Author et al., Journal Year, Vol(Issue):StartPage–EndPage, p.X or Fig.X]

- Always give the **full page range** of the article AND the **specific page or figure**
  where the claim appears.
- If the exact page is uncertain, write `[page uncertain — verify]` rather than guessing.
- If you cannot name the paper precisely (authors, year, journal, volume), write
  "citation needed — manual verification required" rather than fabricating a reference.
- Cite primary studies over reviews where possible; if citing a review, name the primary
  study it references.
- Label each claim as one of: (a) canonical/well-established, (b) COVID-19-specific
  evidence, or (c) speculative/inferred.

---

## Output Format

Produce a **single structured document** with the exact headings below. Do not skip
any section or merge sections across trees.

---

# COVID-19 Recovery CITE-seq Tree Biological Interpretation

## Overview

One paragraph summarizing the overarching biological themes across all 10 trees: what do
the between-group trees collectively suggest about G1 vs G2 differences at T2, and what
do the within-G1 trees collectively suggest about the recovery transition? Note any
convergent patterns (e.g., a split variable appearing across multiple cell types, shared
pathways in both analyses).

---

## Part I: Between-Group Trees (G1 vs G2 at T2)

*These trees identify which T1→T2 delta features distinguish slow recoverers (G1, Moderate
at T2) from fast recoverers (G2, Mild by T2) within each cell type.*

---

### Tree A1: B Cells — G1 vs G2

#### 1. Split Variables

For each unique variable used as a split in this tree:

**[Variable name]** (`prot_*` / `rna_*`)
- *Type*: surface protein / ISG / cytokine / TCR/BCR gene segment / transcription factor /
  lncRNA / other
- *Canonical function*: [one sentence] [citation: Author et al., Journal Year,
  Vol(Issue):Pages, p.X] — label as (a) canonical, (b) COVID-specific, or (c) speculative
- *Delta interpretation*: what does an increase or decrease (T1→T2) suggest about the
  cell's state?
- *Relevance to COVID-19 recovery*: [cite COVID paper if available, or note absence
  of specific evidence]

#### 2. Terminal Node Summary

| Node | Predicted class | N (recovery) | N (stable/G1/G2) | P(G2) | Path from root |
|------|----------------|--------------|-------------------|-------|----------------|
| ...  | ...            | ...          | ...               | ...   | ...            |

*(Fill from the terminal node class counts provided above. P(G2) is the G2 posterior
probability from output.txt. "Path from root" is the sequence of split conditions.)*

Identify the nodes with highest G2 enrichment and highest G1 enrichment. What cell
subpopulations do they represent?

#### 3. Biological Story

3–4 paragraphs constructing a coherent immunological narrative: what does this tree
reveal about B cell biology in fast vs slow COVID-19 recoverers? Draw on published
literature to explain why the discriminating features (split variables and the cell
subpopulations they define) would be associated with recovery speed.

Each paragraph should advance a specific argument (e.g., "Fast-recovering patients show
early resolution of X, which is consistent with Y mechanism [citation]"). Avoid
generic statements.

Suggested structure:
- Para 1: What the highest-ranked root variable reveals about the dominant biology
- Para 2: What the G2-enriched subpopulations (high-G2 terminal nodes) represent
- Para 3: What the G1-enriched subpopulations represent and why they are stuck
- Para 4: How this fits with published COVID-19 B cell or immune resolution literature

#### 4. Caveats

- List any split variables whose role is poorly characterized, ambiguous in delta space,
  or for which no specific citation could be found.
- Flag terminal nodes with very small N (< 100) as potentially unreliable.
- Note any interpretation that is purely speculative (no supporting citation).

---

### Tree A2: CD4+ T Cells — G1 vs G2

*(Sections 1–4, same structure as Tree A1)*

---

### Tree A3: CD8+ T Cells — G1 vs G2

*(Sections 1–4, same structure as Tree A1)*

---

### Tree A4: Monocytes — G1 vs G2

*(Sections 1–4, same structure as Tree A1)*

---

### Tree A5: All T Cells — G1 vs G2

*(Sections 1–4, same structure as Tree A1)*

---

## Part II: Within-G1 Trees (stable vs recovery)

*These trees identify molecular changes specific to the T2→T3 recovery transition in
G1 slow-recovering patients, contrasted with the T1→T2 stable-Moderate period.
A feature that separates "recovery" from "stable" cells is one that behaves differently
across these two time intervals — not necessarily one that is high or low in absolute terms.*

*For this analysis, the biological story is the central deliverable. Use the tree
structure as an entry point into the literature: each split variable is a clue about
which biological processes are activated or resolved during recovery. Build the narrative
by connecting the tree's logic to published COVID-19 immunology.*

---

### Tree B1: B Cells — stable vs recovery

#### 1. Split Variables

Same format as Part I. Additionally, for each variable note:
- Whether it is more interpretable as an *activation/upregulation* marker or a
  *resolution/downregulation* marker during recovery (based on the delta direction at
  the split threshold).

#### 2. Terminal Node Summary

| Node | Predicted class | N (recovery) | N (stable) | P(stable) | Path from root |
|------|----------------|--------------|------------|-----------|----------------|
| ...  | ...            | ...          | ...        | ...       | ...            |

*(P(stable) is the stable posterior from output.txt.)*

Identify the nodes most enriched for "recovery" (T2→T3 transition) and the interpretation
of each recovery-enriched subpopulation.

#### 3. Biological Story

4–5 paragraphs constructing a literature-grounded narrative of B cell recovery biology
in G1 patients. This is the primary deliverable for Part II — go beyond naming the split
variables and explain the underlying immunological processes.

The narrative should answer: What immunological events in B cells mark the transition
from the stable Moderate state (T1→T2) to the recovering Mild state (T2→T3) in slow
recoverers? Why do some B cell subpopulations (defined by the tree path) show this
recovery signature while others do not?

Suggested structure:
- Para 1: What the tree's root split reveals as the dominant biological contrast
  between the two intervals
- Para 2: The biology of the recovery-enriched subpopulations — what cell state are these
  B cells entering during T2→T3?
- Para 3: The biology of the stable-enriched subpopulations — what keeps these cells
  in a non-recovering state during T1→T2?
- Para 4: Connection to known B cell roles in COVID-19 resolution (e.g., class-switching,
  germinal center exit, extrafollicular responses, plasmablast differentiation) [cite
  COVID-19 B cell papers]
- Para 5: How this tree complements the between-group findings (Tree A1) — does it
  identify the same pathway or a distinct one?

#### 4. Caveats

Same format as Part I, plus: note if any split variable's role in the delta space is
difficult to interpret because the two intervals (stable: T1→T2, recovery: T2→T3)
have different reference timepoints.

---

### Tree B2: CD4+ T Cells — stable vs recovery

*(Sections 1–4, same structure as Tree B1)*

---

### Tree B3: CD8+ T Cells — stable vs recovery

*(Sections 1–4, same structure as Tree B1)*

---

### Tree B4: Monocytes — stable vs recovery

*(Sections 1–4, same structure as Tree B1)*

---

### Tree B5: All T Cells — stable vs recovery

*(Sections 1–4, same structure as Tree B1)*

---

## Part III: Cross-Tree Synthesis

### Shared Split Variables

A table of any variable appearing in more than one tree:

| Variable | Trees where it appears | Consistent role across trees? |
|----------|----------------------|-------------------------------|
| ...      | ...                  | ...                           |

For each shared variable, one sentence on whether its role is consistent (same direction,
same biological interpretation) or context-dependent across cell types.

### Between vs Within-G1 Comparison

For each cell type (B cells, CD4T, CD8T, Monocytes, All T), one paragraph:
- Do Analysis A (between: G1 vs G2) and Analysis B (within_g1: stable vs recovery)
  implicate the same molecular pathways or different ones?
- If the same: does the between-group tree identify a pre-existing difference at T2
  that the within-G1 tree shows is then resolved at T3?
- If different: what does the divergence reveal? (E.g., the between-group difference
  might reflect innate immune speed; the within-G1 recovery signature might reflect
  adaptive resolution.)

### Proposed Biological Model

A numbered list of steps describing the immune trajectory of G1 slow-recovering patients,
integrating findings from all 10 trees:

1. At baseline (T1): [shared starting state for G1 and G2]
2. By T2 in G2 (fast recovery): [what has changed — from between trees]
3. By T2 in G1 (slow recovery): [what differs — from between trees]
4. From T2 to T3 in G1 (recovery transition): [what changes — from within_g1 trees]
5. Cell-type-specific contributions: [B cells do X; monocytes do Y; T cells do Z]

Each step supported by inline citations. Flag steps that are speculative.

---

## Reference List

Numbered list of all cited papers:

[N] LastName A, LastName B, et al. Full title. *Journal*. Year;Vol(Issue):StartPage–EndPage.

Order alphabetically by first author's last name. Mark entries with an asterisk (*) if
any page citation for that paper was flagged `[page uncertain — verify]`.
