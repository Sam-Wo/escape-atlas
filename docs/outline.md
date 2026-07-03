# ESCAPE — narrative & structure map

> The skeleton for the platform+review preprint. `rationale.md` = the why; `mechanisms.md` = the
> scientific spine (origin framework + results); this = **how the story is organized so we don't
> lose track**. Living document — update the claims ledger as datasets land.

---

## 0 · The niche, in one sentence

> Existing resources catalogue **which genes** are up in resistance, organized **by cancer type**.
> ESCAPE decomposes resistance **by origin** — *where the resistant state comes from* (pre-existing
> selection ⟷ induced plasticity, + genetic, + microenvironmental) — **lineage-resolved, with the
> controls to defend it**, and asks how that origin-mix varies across the treatment × indication grid.
> The unit of the atlas is an **escape program with an origin call**, not a gene.

---

## 1 · The organizing decision (the part you were unsure about)

Three axes exist; pick which is the spine and which are facets:

| Axis | Role | Why |
|---|---|---|
| **Origin** (pre-existing ⟷ induced; +genetic, +microenv) | **PRIMARY — the spine / the answer** | This is the under-served question and our contribution. Everything is reported as an origin call. |
| **Treatment class** (targeted · ICI · chemo · ADC) | **Primary FACET — how the survey is sectioned** | The selective pressure shapes the escape route more than tissue does. Organizing here is *not* what portals already do. |
| **Indication** (EGFR-NSCLC, BRAF-melanoma, …) | **Secondary facet — the contrast WITHIN a treatment class** | Indications are the cross-study replicates/divergence points; organizing *by* them = the existing-portal default we differentiate from. |

**Verdict: section the mechanism survey BY TREATMENT CLASS; use INDICATION as the within-class
contrast; report ORIGIN as the computed value.** Comprehensiveness lives in *coverage of the grid*;
the niche lives in *analytical depth* (computed origin calls + lineage + controls + honest gaps).

---

## 2 · The narrative spine (visual)

```
┌──────────────────────────────────────────────────────────────────────┐
│ 1 · THE PROBLEM                                                        │
│     resistance is the ceiling on nearly every therapy — where/when/how │
│     it bites; the universal sensitive → drug-tolerant → resistant      │
│     trajectory; the thesis: "resistance is not ONE thing"              │
└───────────────────────────────┬──────────────────────────────────────┘
                                 ▼
┌──────────────────────────────────────────────────────────────────────┐
│ 2 · THE FRAME  (our niche)                                             │
│     classify every escape program by ORIGIN, not gene-list:            │
│        pre-existing (selection) ⟷ induced (plasticity)                 │
│        + genetic (acquired mutation)   + microenvironmental / clonal   │
│     HOW you tell them apart  →  evidence → inference table             │
│        (back-projection · lineage heritability · survivor-priming ·    │
│         pseudotime↔real-time · scTCR clonal dynamics)                  │
└───────────────────────────────┬──────────────────────────────────────┘
                                 ▼
┌──────────────────────────────────────────────────────────────────────┐
│ 3 · MECHANISMS  — surveyed BY TREATMENT CLASS (the selective pressure) │
│     rows = drug class · indication = contrast within · ORIGIN = value  │
│     (the coverage grid, below)                                         │
└───────────────────────────────┬──────────────────────────────────────┘
                                 ▼
┌──────────────────────────────────────────────────────────────────────┐
│ 4 · EVIDENCE  — what the DATA can actually claim (honest ledger)       │
│     per dataset: design → what it CAN / CAN'T resolve → the call       │
│     methodological result: BULK vs SINGLE-CELL+LINEAGE — same samples, │
│     different mechanism → why this atlas must be lineage-resolved      │
└───────────────────────────────┬──────────────────────────────────────┘
                                 ▼
┌──────────────────────────────────────────────────────────────────────┐
│ 5 · SYNTHESIS  (the payoff)                                            │
│     does the origin-mix CONVERGE or DIVERGE across the grid?           │
│     current read: a SHARED heritable substrate, with induced vs        │
│     pre-existing contributions that differ by class & by what the      │
│     design can resolve. Divergence is the result.                      │
└──────────────────────────────────────────────────────────────────────┘
```

---

## 3 · The coverage grid (doubles as the roadmap)

```
                          ORIGIN of the escape state  (computed where data allows)
                          pre-existing  ◀────────────────▶  induced        status
 TREATMENT CLASS │ indication
 ════════════════╪══════════════════════════════════════════════════════════════════
 TARGETED        │ EGFR-NSCLC                        ███████ induced-on-heritable   ✅ SOLID  (GSE150949 + GSE149383)
 (TKI, BRAF/MEK) │ BRAF-melanoma   ███████ pre-existing (heritable + primed)        ✅ SOLID  (GSE279162 FateMap)
                 │                                                                  ✗ GSE260499 is HASH-multiplexed (TotalSeq-A), NOT
                 │                                                                    lineage-barcoded -> a kinetic time course, not the
                 │                                                                    heritability replicate sought; not used (see log)
 ────────────────┼──────────────────────────────────────────────────────────────────
 IMMUNOTHERAPY   │ NSCLC           tumor-intrinsic: MHC-II/IFN↓ + EMT↑ in non-       ◑ OPENED, EXPLORATORY (GSE233203; n=3v4; ABCP combo)
 (ICI)           │ (GSE233203)     responders = PRE-EXISTING immune-evasion          needs a PATIENT-TUMOR mode (malignant-restrict +
                 │                 T-cell replacement⟷reinvigoration = still a gap    pseudobulk + CNV); whole-sample call was composition-
                 │                 (no format-clean scTCR tumor deposit)             confounded & quarantined; melanoma tumor-ICB = format-hostile
 ────────────────┼──────────────────────────────────────────────────────────────────
 CHEMO           │ via melanoma    cisplatin + doxorubicin arms of GSE279162       ◑ CROSS-CLASS: shares targeted reservoir+state (04c ✅)
                 │ (GSE279162)     = a convergence probe, not an indication          patient chemo (HGSOC platinum GSE165897) = induced-only, later
 ────────────────┼──────────────────────────────────────────────────────────────────
 ADC             │ topo-I / DXd …  target-loss / dedifferentiation                  ◔ SPARSE single-cell — table for now
 ════════════════╧══════════════════════════════════════════════════════════════════
 GENETIC axis (T790M / C797S / MET-amp / BRAF) — NOT callable from scRNA; overlay via
 clinical-genomic cohorts (GENIE / TCGA) for frequency + outcome.    ☐ planned overlay

 ORTHOGONAL SUPPORT LAYERS (attach to a program, never a parallel atlas):
   • bulk RNA pre/post-tx + outcome  → replication + survival   • CRISPR/DepMap → causal filter
```

Legend: ✅ solid (≥1 clone- or time-controlled call) · ◔ partial/pending · ☐ gap.

---

## 4 · Section-by-section (what each delivers)

1. **The problem.** Clinical burden; the recurrent sensitive→tolerant→resistant arc; why "one
   mechanism per cancer" is wrong; set up origin as the missing organizing principle.
2. **The frame.** Define the origin axis operationally; the evidence→inference table; the controls
   that make each call defensible (this is the credibility spine for a no-peer-review preprint).
3. **Mechanisms by treatment class.** Per class: the canonical escape route, then *its origin-mix*,
   with indications as contrasts. Targeted is the worked anchor; ICI/chemo/ADC are mapped + cited,
   computed where data permits.
4. **Evidence / what we can claim.** The honest ledger — every dataset tagged by what its *design*
   can resolve (time course → induction; lineage → heritability; endpoint-only → neither). Houses
   the **bulk vs single-cell+lineage** demonstration as the method-justification figure.
5. **Synthesis.** The convergence/divergence read across the grid; the shared-substrate finding;
   what's claimable now vs flagged open.

---

## 5 · Claims ledger (LIVING — only state what a design supports)

| Claim | Support | Strength |
|---|---|---|
| EGFR persister *program* is **induced** | pseudotime↔real-time, 2 drugs/platforms (GSE150949 ρ=0.29, GSE149383 ρ=0.49) | **solid (replicated)** |
| EGFR persister *fate* is **heritable** | clone R²=0.31 gate-ctrl, p≈0 (GSE150949 barcodes) | **solid** |
| BRAF-melanoma resistance is **pre-existing** (heritable + primed) | clone R²=0.14 gate-ctrl p≈0, survivor-priming CLES 0.52 p=0.01 (GSE279162 FateMap) | **solid (single dataset)** |
| A **shared heritable substrate** across both indications | clone explains fate in both | **suggestive — needs ≥1 more system** |
| Melanoma *induction* contribution | — | **untestable yet** (no time course) → need a BRAFi persister time-course |
| ICI (NSCLC) tumor-intrinsic resistance is **pre-existing** (immune-evasion + EMT) | GSE233203 malignant-only pseudobulk (3R vs 4NR): MHC-II ↓ (CD74/HLA-DRA/DRB1/DQA1), IFN ↓ (IRF1 p=0.02, JAK2 p=0.00), EMT ↑ (VIM +0.73, AXL) | **exploratory (n=3v4, ABCP combo, composition-controlled)** |
| ICI whole-sample R-vs-NR "signature" | RETRACTED — composition artifact (NR 48% fibroblast/3% immune vs R 19%/46%; escape score Fib 0.63 > Mal 0.43 > Imm −0.45); quarantined from programs_all | **rejected — needs malignant restriction** |
| ICI escape = T-cell clonal replacement vs reinvigoration | — | **not started** (no format-clean scTCR tumor deposit) |
| Bulk ≠ single-cell for *mechanism* (composition + origin) | stage 04d across 5 datasets: GSE279162 41% + GSE233203 43% dominant composition shift (bulk reads "acquired EMT/evasion", lineage/pseudobulk calls "pre-existing"); pure-epithelial EGFR (0% shift) exposes the orthogonal selection-vs-induction collapse | **solid (own data, 5 datasets)** |
| **Cross-drug-class convergence** in melanoma (targeted vs chemo): a shared pre-existing reservoir + shared resistant state | GSE279162 5-arm (04c): survivor-clone reservoir overlap 1.7× (hypergeom p≈0), per-clone fate ρ=+0.65 (observed-in-both), state ρ 0.60 cross-class vs 0.83 within-class | **solid (own data, 1 dataset; partial — ~1.7×, drug-specific component remains)** |
| Doxorubicin = *distinct* reservoir | RETRACTED — was a zero-fill/detection artifact; observed-in-both flips ρ −0.2→+0.6 (doxo shares reservoir) | **rejected** |

**Rule:** a claim enters the preprint only with a row here naming the design that supports it; gaps
are stated as gaps, not glossed.
