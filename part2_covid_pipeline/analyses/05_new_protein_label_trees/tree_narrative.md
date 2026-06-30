# Narrative Interpretation of the `05_new_protein_label_trees` GUIDE Trees

Publication-register interpretation of all ten trees (`within_g1/` and `between/` × {AllT, Bcells,
CD4T, CD8T, Monocytes}), written to be lifted into a manuscript. Each tree gets one paragraph that
(i) names the primary bifurcation and its biology, (ii) where a genuine co-regulated module exists,
describes it from the post-hoc correlation analysis, and (iii) draws the surface-biomarker
implication. Quantitative claims are real: χ² values are 1-df root statistics from `output.txt`;
ρ are **partial within-patient Spearman** from `correlation_analysis/.../*_wp.csv`; *n* is the number
of contributing patients (`n_eff`). Companion analytical document: `tree_interpretation.md`.

**Two rules enforced throughout (see `tree_interpretation.md` §0e, §F):**
1. **Direction.** In `within_g1` the two classes use *different* reference timepoints
   (`stable`=T2−T1, `recovery`=T3−T2), so the sign of a split is **not** read as up-/down-regulation
   during recovery — the marker *distinguishes* the intervals; the true trajectory is to be shown
   from per-patient T1/T2/T3 levels. In `between`, both classes share the T1→T2 reference, so
   directional statements (G1 vs G2) are made at face value.
2. **Modules.** The "co-regulated module" framing is used **only** where the correlation table
   actually supports it — adequate contributing patients and biologically real members. Nodes whose
   top correlates are sparse/ambient genes (`HBB`, `PF4V1`, `MYL9`, Ig-V loci) or rest on very few
   patients are reported as such, not dressed as modules. All correlations denote **co-state, not
   causation** (co-markers do not reproduce the split; `r_partition`≈0).

---

## Part I — `within_g1`: the recovery transition (T2→T3) vs. maintained disease (T1→T2)

### CD8⁺ T cells

In the CD8⁺ T-cell compartment the strongest discriminator between the recovery and
maintained-disease intervals is the change in \texttt{IFI27} (χ² = 6.5×10³; Fig.~\ref{fig:cd8w}A),
a canonical type-I interferon-stimulated gene and validated COVID-19 severity biomarker, with
\texttt{IFI44L} ranked immediately behind it — implicating a coordinated ISG response rather than a
single transcript. We interpret \texttt{IFI27} as *separating* the two intervals and do not assign a
direction of change to the split sign, since the two classes are referenced to different timepoints;
the per-patient \texttt{IFI27} trajectory is resolved separately (Fig.~\ref{fig:cd8w}C). Because the
node's transcriptional co-correlates here are dominated by platelet/erythroid ambient signal
(\texttt{PF4V1}, \texttt{MYL9}; only \texttt{GBP6} is a co-induced ISG), we translate the axis
through its **surface phenotype** instead: partial within-patient correlation (n = 27 patients)
shows the \texttt{IFI27} axis co-marking a \texttt{CD38}⁺ \texttt{CD71}⁺ (interferon-driven
activation; ρ = +0.27, +0.25) \texttt{CD31}-low (loss of the naïve compartment; ρ = −0.38) CD8 state.
These antibody-measurable surface markers provide a stratification handle for the same activated,
less-naïve population that is robust to the dropout afflicting low-abundance transcripts.

### Monocytes

Within the slow-recoverer monocyte compartment the dominant axis is anchored on \texttt{CST7}
(cystatin-F), an interferon-responsive cytotoxic-granule constituent and the top-ranked root
variable (χ² = 1.3×10⁴; Fig.~\ref{fig:monow}A); \texttt{CST7} *distinguishes* the recovery interval
from the maintained-disease interval, with the direction deferred to the per-patient trajectory.
The strength of this node is its module structure: partial within-patient correlation (n = 27)
shows \texttt{CST7} leading a coherent cytotoxic-effector module — \texttt{PRF1} (perforin, ρ = 0.48),
\texttt{GZMA} (granzyme A, ρ = 0.46), \texttt{KLRB1} (CD161, ρ = 0.45) and \texttt{CD8B} (ρ = 0.45) —
co-regulated with the anti-inflammatory macrophage receptors \texttt{VSIG4} (ρ = 0.48) and
\texttt{IL1R2} (decoy IL-1 receptor, ρ = 0.58). The interval contrast is therefore carried by a
coordinated cytotoxic-granule / immunoregulatory program rather than a single transcript, lending
the signature the reproducibility required for clinical translation; its ADT-panel counterparts
(\texttt{CD8}, \texttt{CD161}) offer dropout-resistant proxies for the same axis.

### CD4⁺ T cells

The CD4⁺ tree is structured at its root by a sparse immunoglobulin-locus partition (\texttt{IGLV3-1};
likely plasmablast/ambient and treated as technical), but its interpretable backbone is the
recurrent split on \texttt{ADGRG1} (GPR56; χ² rank #5 at root), a marker of terminally
differentiated cytotoxic effector lymphocytes. This node carries the clearest functional module of
any CD4 split (within-patient, n = 27 patients; Fig.~\ref{fig:cd4w}): \texttt{ADGRG1} co-regulates
with a textbook cytotoxic / TEMRA program — \texttt{GZMB} (ρ = 0.73), \texttt{FGFBP2} (0.78),
\texttt{S1PR5} (0.71), \texttt{SPON2} (0.75), \texttt{FCRL6} (0.79) and the Tfh-associated
\texttt{ASCL2} (0.73) — with concordant surface markers \texttt{KLRG1} (ρ = 0.33), \texttt{CD244/2B4}
(0.32) and \texttt{CD56} (0.27). The presence of a cytotoxic-effector CD4 module among the
discriminating features indicates that the recovery contrast in CD4⁺ cells tracks the
expansion/contraction of a terminally differentiated effector subset rather than a bulk-population
shift, with \texttt{KLRG1} and \texttt{CD244} as accessible surface readouts.

### B cells

The B-cell tree is the weakest of the five (root χ² ≈ 1.3×10³ at \texttt{ST6GALNAC3}; n = 3,890),
and most of its structure is carved by sparse immunoglobulin-V loci. \texttt{IFI27} does recur as a
substantive split (χ² rank #16; n = 26 patients), echoing the interferon signal seen in the T-cell
trees, but its within-patient correlates are a mixture of sparse and histone transcripts without a
coherent surface module (top protein associations |ρ| ≤ 0.27), so we report \texttt{IFI27} here as a
reproducible *marker* of the interval contrast in B cells while declining to over-interpret a module.
This compartment is best regarded as corroborating the interferon theme at low resolution rather than
contributing an independent biomarker.

### Pan–T cells (AllT)

The pooled-T tree is dominated by sparse-gene partitions at and near its root (\texttt{KIFC3},
\texttt{IGLV3-1}), but two interpretable islands recur. \texttt{NCAM1} (CD56; substantive split,
n = 24 patients) co-marks an NK/cytotoxic surface program — \texttt{Siglec-7} (ρ = 0.43),
\texttt{CD33} (0.40), \texttt{CD155/PVR} (0.39) and \texttt{HLA-DR} (0.38) — identifying the
NK/NKT-like fraction within the pooled population as a discriminating axis. \texttt{IFI27} reappears
deeper in the tree, reinforcing the interferon signal of the CD8 compartment, although (as in CD8⁺
cells) its node-level correlates are ambient-dominated (\texttt{HBB}, platelet \texttt{CD41}) and are
not interpreted as a transcriptional module. The pooled tree thus recapitulates the two robust
themes — interferon response and an NK/cytotoxic axis — without adding a new independent signature.

---

## Part II — `between`: fast (G2) vs. slow (G1) recovery, over the T1→T2 interval

### CD8⁺ T cells

The primary bifurcation separating fast (G2) from slow (G1) recoverers is defined not by a transcript
but by the surface co-receptor \texttt{CD31} (PECAM-1; χ² = 4.4×10³; Fig.~\ref{fig:cd8b}A). Cells
retaining their baseline \texttt{CD31} program partition toward the rapidly-resolving G2 trajectory,
whereas relative loss of \texttt{CD31} — a marker of the naïve / non-acutely-activated CD8 pool —
characterises the slow-resolving G1 context, consistent with a shift away from the naïve compartment
in delayed recovery; because both cohorts share the T1→T2 reference this contrast is directional at
face value. Correlation analysis (within-patient, n = 41 patients) recovers a co-regulated surface
module rather than an isolated marker: the \texttt{CD31} axis co-varies with the inhibitory and
activation receptors \texttt{CD305/LAIR1} (ρ = 0.34), \texttt{CD328/Siglec-7} (0.31), \texttt{CD11b}
(0.28) and \texttt{CD11c} (0.26), together with the myelomonocytic transcripts \texttt{FCN1} and
\texttt{MNDA} (ρ ≈ −0.32), indicating that the \texttt{CD31}-low context of slow recovery is a
broader activated/regulatory effector state. Because these are co-expressed surface proteins on the
same ADT panel, any of \texttt{CD31}, \texttt{LAIR1} or \texttt{Siglec-7} provides an antibody-based
stratification handle robust to transcript dropout.

### CD4⁺ T cells

In CD4⁺ cells the tree splits at its root on γδ-lineage transcripts (\texttt{TRDC}, \texttt{TRDV1};
read as γδ-T/ambient contamination rather than CD4 biology), but surface \texttt{CD31} and
\texttt{CLEC12A} rank #2–3 at the root, echoing the CD8 and monocyte compartments. The interpretable
node is \texttt{CXCL8} (IL-8; n = 34 patients), a neutrophil chemokine elevated in severe,
slow-resolving COVID-19. Its split behaviour is non-monotonic — fast recoverers occupy both extremes
of \texttt{CXCL8} change — so we present \texttt{CXCL8} as informative about recovery *speed* without
a simple "down-equals-fast" reading. The within-patient correlates are most coherent on the surface:
the \texttt{CXCL8} axis tracks \texttt{CD64} (ρ = −0.58), \texttt{CD38} (−0.52), \texttt{CD155/PVR}
(−0.50) and \texttt{CD31} (−0.49), against \texttt{CD4} (+0.56) — i.e. an inflammatory
myeloid/activation surface program (\texttt{CD64}, \texttt{CD38}) inversely coupled to the
\texttt{CD31}-defined naïve axis, linking the chemokine signal back to the same naïve↔activated
balance that defines the CD8 tree.

### Monocytes

The monocyte tree separates fast from slow recoverers but its node-level interpretation must be
cautious. The root and bulk nodes split on sparse/uncharacterised loci (\texttt{AC123595.1},
\texttt{ODAPH}), while \texttt{NKG7} — a cytotoxic-granule gene — is the second-ranked root variable,
placing a cytotoxic/innate-effector signal at the top of the ranking alongside \texttt{CST7} and
\texttt{RNASE1}. The deeper splits on surface \texttt{CLEC12A}, \texttt{CD11c} and \texttt{CD31}
*appear* to define a myeloid-activation module, **but their correlation support rests on only 2–7
contributing patients** and is therefore reported as unreliable (the canonical small-node artifact),
not as a validated signature. The defensible statement for this compartment is that recovery speed
associates with an \texttt{NKG7}/\texttt{CST7}/\texttt{RNASE1} cytotoxic-innate axis at the
ranking level; the monocyte surface-protein module requires confirmation in a larger patient set
before it can support biomarker claims.

### Pan–T cells (AllT)

The pooled-T between-group tree is the lowest-information of the ten: its root and every subsequent
split fall on immunoglobulin-V and antisense/lincRNA loci (\texttt{IGLV2-11}, \texttt{LINC00482},
\texttt{IGHV7-81}, \texttt{MIR3150BHG}), and the largest node (N ≈ 22,000) is a classic
patient-identifier carve-off. Consistent with this, the root's within-patient correlates (n = 41)
are an essentially pure immunoglobulin module. The only interpretable hint is the root-ranking
appearance of \texttt{NCAM1} (CD56) and \texttt{CD160} — pointing, like the within-G1 pooled tree, to
an NK/cytotoxic axis — but the tree's partitions themselves are not biologically interpretable and
its predictions should be treated as resting on sparse-gene structure rather than immune state.

### B cells

The B-cell between-group tree is small (n = 3,524) and weak (root χ² ≈ 1.2×10³ at \texttt{GALNT6}).
Surface markers do surface — \texttt{CD16}, \texttt{CRTH2/CD294} and \texttt{Siglec-7} appear among
the higher-ranked variables, and the substantive \texttt{MGAT5} node (N-glycan branching; n = 31
patients) co-correlates with a mild cytotoxic/contaminating signal (\texttt{GZMK}, \texttt{CD2}) —
but the surface associations are weak (|ρ| ≤ 0.29) and several protein hits (\texttt{CD66B} on B
cells) are most plausibly granulocyte-doublet artifacts. We report this compartment as having limited
interpretable signal; any biomarker inference from it should await a larger B-cell sample.

---

## Interpretation caveats (condensed)

- **Most bulk structure is technical.** Across both folds, the largest terminal nodes are carved by
  near-zero-threshold sparse genes (Ig-V, TCR-V, antisense/lincRNA, platelet/erythroid contamination
  such as \texttt{HBB}, \texttt{PF4V1}, \texttt{MYL9}). These are not narrated as biology.
- **Direction vs. discrimination.** For `within_g1` markers (IFI27, CST7, ADGRG1, NCAM1) the trees
  establish *that the marker discriminates the two intervals*, not the sign of change during
  recovery; resolve direction from per-patient T1/T2/T3 trajectories.
- **Module honesty.** "Co-regulated module" is claimed only for nodes with real members and adequate
  contributing patients (CST7, ADGRG1, CD31, NCAM1, CXCL8). The `between/Monocytes` surface module
  (CLEC12A/CD11c/CD31) is **excluded** as a 2–7-patient artifact.
- **Co-state, not causation.** Every correlation describes cell-level co-variation; none of the
  co-markers reproduces its split (`r_partition`≈0), and none is evidence of a causal driver of
  recovery. Protein's independent outcome-association (its top-10 root χ² ranking, `output.txt`) is
  the stronger basis for biomarker claims.
- **Fit.** Trees are unpruned with low resubstitution error (1–4%); these are training estimates and
  overstate generalisation. Cross-validated replication is the natural next step.
