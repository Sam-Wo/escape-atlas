# Mechanisms of escape — a decomposition framework

> The scientific spine of ESCAPE. `CLAUDE.md` is the operational *why+rules*; `PLAN.md` is
> the *how*; this is the **what we are actually measuring and claiming**. It is written to
> double as the conceptual core of the planned platform+review preprint.

---

## 1. "Resistance mechanism" is not one thing — it has an *origin axis*

When a tumour survives therapy, the surviving cells got there by a **mixture** of routes.
The deliverable of ESCAPE is not "the mechanism" for a cancer/drug — it is to **quantify the
mixture**, with controls, and then to ask **how the mixture differs across indications**.
We do not expect a single answer; divergence between systems is itself the result.

We classify every escape **program** (a coherent transcriptional state/signature associated
with survival) by its **origin**:

| Origin | Operational definition | Reversible? | Where it dominates (hypothesis) |
|---|---|---|---|
| **Pre-existing (selection)** | A primed subpopulation already exists *before* drug; therapy selects it. Detectable as a rare high-scoring tail in treatment-naïve cells, and/or as heritable (clone-linked) fate. | Variable | rare-cell persister reservoirs |
| **Induced (plasticity)** | The tolerant state is *reprogrammed into* under drug; cells transition into it along a trajectory. | Often (drug holiday → revert) | non-genetic drug-tolerant persisters |
| **Genetic (acquired)** | A new somatic mutation / CNV arises and is selected (e.g. EGFR T790M, C797S; MET amplification). | No | late, stable resistance |
| **Microenvironmental / clonal** | Resistance lives in the TME or in **immune clonal dynamics** — replacement (new clones recruited) vs reinvigoration (resident clones reactivated) — not in the cancer cell itself. | — | ICB / immunotherapy |

These co-occur within one tumour. A cell can be **pre-existingly primed *and* further induced**;
genetic resistance often rides on a non-genetic persister that bought time. The framework's job
is to attribute, not to force a winner.

---

## 2. How you tell them apart — evidence → inference

The origin axis is only science if each call is backed by a discriminating measurement. The
portable **mechanism-origin module** runs the analyses below wherever the data supports them.

| Evidence (what you measure) | Inference | Method | Data requirement |
|---|---|---|---|
| Escape signature scored on **treatment-naïve** cells shows a rare high tail | **pre-existing** priming | back-projection: within-baseline tail-excess (z-scored *within* naïve cells → depth-immune) vs random equal-size gene-set null, **batch-controlled** per sample; **withheld if baseline depth is confounded** | a drug-naïve arm |
| Survivor cells trace to **specific pre-marked lineages**; sister cells (same clone) are more alike than random pairs | **pre-existing** (heritable) | clonal/lineage tracing; intra- vs inter-clone distance in PC space; clone fate bias | lineage barcodes or paired scTCR |
| Naïve cells of *surviving* clones already over-express the escape program vs naïve cells of *dying* clones | **pre-existing** (the cleanest test) | day0 program score, surviving vs non-surviving clones (clones shared pre/post) | barcodes spanning pre **and** post |
| A **continuous** sensitive→persister transition over a time course; common within-clone drift | **induced** | pseudotime (DPT); time-resolved DE; within-clone direction of change | a treatment **time course** |
| RNA velocity points sensitive→persister | **induced** (directional) | scVelo | spliced/unspliced (velocyto/BAMs) — *often unavailable* |
| New SNVs/CNVs appear **only post-treatment** | **genetic acquired** | CNV-from-expression (inferCNV); variant calling | raw reads / DNA — *usually out of scope for processed scRNA* |
| Post-treatment T-cell clones are **new** vs **expanded residents** | **clonal replacement vs reinvigoration** | paired scTCR clonotype tracking pre/post | longitudinal scTCR |

Two honesty rails that travel with every call: **(a)** a "shared persister state" must be defended
against the residual-batch-artifact alternative (integration diagnostics + negative controls — see
`CLAUDE.md` scientific guardrail); **(b)** single-cell p-values are inflated by pseudoreplication —
effect sizes and clone-level / pseudobulk statistics are the defensible ones.

---

## 3. The artifacts (the "answer" layer)

The module emits machine-readable, cross-system-comparable tables under `data/derived/<system>/`:

- **`programs.parquet`** — one row per escape program: `program_id`, `system`, `dataset_id`,
  `description`, `origin` (∈ pre_existing | induced | genetic | microenvironmental | mixed),
  `origin_confidence`, `evidence_preexisting`, `evidence_induced`, `n_genes`, `top_genes`,
  `controls`, `notes`. **This table, compared across systems, *is* the cross-indication result.**
- **`clones.parquet`** (where lineage/TCR exists) — one row per clone: `clone_id`, `dataset_id`,
  `system`, `n_cells`, `timepoints`, `fate_entropy` (state spread), `dominant_state`,
  `day0_program_score`, `survives_to_late`, `fitness` (late:early abundance ratio),
  `heritability` (share of state variance explained by clone).
- **`origin_scorecard.json`** — per system, the headline decomposition: estimated weight of
  pre-existing vs induced (vs genetic / microenvironmental), each with its supporting statistic
  and the controls that survived.

---

## 4. Worked example — EGFR-NSCLC / GSE150949 (Watermelon, PC9 + osimertinib)

This dataset is the proof-of-concept because it carries **both** ingredients the framework needs:
an expressed **lineage barcode** (35,792 / 56,419 cells; 2,939 clones ≥3 cells; **1,340 clones span
day-0 ↔ day-14**) **and** a treatment **time course** (day 0 → 3 → 7 → 14). It therefore lets us
test pre-existing *and* induced contributions in one system — the only one of our three datasets
that can.

Tests run (`pipeline/04b_mechanism/`). The escape signature is the top-50 up-in-treated DE genes
**after stripping mito/ribosomal/housekeeping genes** (depth artifacts), scored with an
expression-matched background (`sc.tl.score_genes`):
1. **Pre-existing priming** — (a) *back-projection*: an excess high-scoring tail **within** naïve
   cells (z-scored within baseline, so immune to depth shifts; vs random equal-size gene-set null,
   batch-controlled); (b) *survivor-priming*: do day-0 cells of clones that **survive** to day-14
   already score higher than day-0 cells of clones that don't (Mann-Whitney)?
2. **Heritability of fate** — variance of late-cell escape score explained by clone identity (R²
   vs label-permuted null), **gate-controlled** by residualising the FACS sort.
3. **Induced transition** — DPT pseudotime rooted in sensitive cells, correlated with **real
   treatment time**; plus within-clone day-0→late drift.

### Results (full 56,419-cell run; `origin_scorecard.json`)

35,792 barcoded cells · 2,939 clones (≥3 cells) · **1,340 clones span day-0 ↔ day-14**.
**Origin call: _mixed_ — an induced program on a heritable substrate.** The two contributions are
separable and point in *different* directions, which is the whole point of the decomposition:

- **The persister _program_ is induced, not pre-encoded.** Two independent priming tests are
  negative: *survivor-priming* — day-0 cells whose clone survives to day-14 do **not** pre-express
  the persister signature (CLES 0.44, n.s.); and *back-projection* — naïve cells show only a weak
  excess high-scoring tail (3.9% vs 2.9% null, 1.36×, below our 1.5× call threshold). The program
  instead **rises along pseudotime** (Spearman ρ vs real treatment time = 0.29; vs escape score =
  0.67), and the **same 1,340 lineages** appear as sensitive cells at day-0 *and* persister cells at
  day-14 — the state is acquired *within* a lineage, not carried by separate pre-committed clones.
- **But persister _fate_ is heritable.** Among co-treated day-14 cells, **clone identity explains
  R² = 0.55** of escape-score variance (permuted-label null 0.08, p ≈ 0); after residualising the
  FACS proliferation gate (a necessary control, since the sort gate co-varies with state), **R² =
  0.31 still survives (p ≈ 0)**. Sisters converge — there is a pre-existing, heritable bias on
  *which* persister state a cell reaches, even though the program itself is drug-induced.

**Read-out:** in EGFR-NSCLC the drug-tolerant persister is best described as a **reversible induced
program running on a heritable substrate** — neither "pre-existing selection" nor "pure plasticity"
alone is right. This is the kind of resolved, non-trivial answer the platform is built to produce.

**Honesty rails.** The *magnitude* of within-clone drift is partly definitional (the signature is
derived from the same contrast), so the independent induced evidence we lean on is **pseudotime↔
real-time**, not drift size. **RNA velocity** is unavailable (no spliced/unspliced layers).
**Somatic-mutation calls** (T790M / C797S / MET-amp) are not derivable — data-limited, not negative.

### Results — within-indication replication (GSE149383, erlotinib, Drop-seq)

A **second EGFR dataset** — PC9 under **erlotinib**, **Drop-seq**, a Day 0→11 time course (2,275
cells; no lineage barcodes) — replicates the **induced** half in an independent drug and platform.
Pseudotime tracks real treatment time at **ρ = 0.49** (stronger than GSE150949's 0.29). The
pre-existing back-projection is **withheld from the origin call**: naïve (Day-0) cells are sequenced
at **0.42×** the treated cells' median depth, so the self-derived signature test is depth-confounded
(and is non-significant anyway, 1.0×). **Origin call: `induced`.** The two EGFR datasets agree that
the escape *program* is acquired; only the barcoded one (GSE150949) can additionally resolve the
heritable-*fate* layer. The depth guard firing here, rather than emitting a false "pre-existing"
call, is the kind of self-policing that has to substitute for peer review.

### Results — cross-indication (GSE108383, BRAF-melanoma) → origin *not decomposable here*

The BRAF-melanoma anchor (451Lu & A375, parental vs **stable BRAFi-resistant** lines, 327 Fluidigm
cells) returns **`unresolved`** — and *why* is the point. This dataset is **endpoint-only** (no time
course, no lineage), so **induction cannot be tested** at all. The one testable axis — a pre-existing
primed subpopulation in parental cells — is **negative**, and we checked it the correct way: cell
line dominates the embedding (PC mean|t| 9.5 for line vs 5.8 for state), so the back-projection is run
**per cell line**; both are null (451Lu 0.85×, A375 0.50×, p≈1; **zero** parental cells above the
resistant-median in either line). Baseline depth also differs 1.7×. So despite the SAKE report of
rare pre-existing resistant cells, **this dataset's design cannot decompose origin** — a clean
negative/limitation, not a finding. The lesson is structural: **origin decomposition requires a time
course (for induction) or lineage tracing (for heritability); a clean endpoint contrast of stable
resistant lines cannot supply either.** Closing this needs a BRAFi *persister time-course* or
barcoded melanoma dataset (a defined Phase-3 next step), not more analysis of this one.

### Results — BRAF-melanoma, properly powered (GSE279162, WM989 FateMap) → `pre_existing`

The upgrade landed. **GSE279162** is WM989 (BRAF-V600E) under **dabrafenib (BRAFi)** and **trametinib
(MEKi)** with **3 untreated replicates** — 29,488 cells after QC, and crucially **lineage-barcoded**:
the FateMap clonal barcodes are deposited as 153,055 `Custom` "Lin" features inside the count matrix
(alongside 36,601 genes), so a per-cell clone is recovered by argmax (**14,840 cells barcoded; 1,565
clones; 345 span naïve↔resistant**). This makes melanoma's origin decomposable for the first time —
and the answer is the **opposite end of the axis from EGFR**:

- **Heritable fate:** among resistant cells, **clone identity explains R² = 0.14** of escape-score
  variance after gate-controlling the drug/replicate batch (permuted null 0.02, **p ≈ 0**, 149 clones).
- **Survivor-priming positive:** naïve cells of clones that survive to resistance score higher than
  naïve cells of clones that don't (**CLES 0.52, p = 0.01**) — a primed precursor signal, the WM989
  "rare pre-existing cell" story, recovered independently.
- **Back-projection withheld** (naïve cells sequenced 3.1× deeper than resistant → depth-confounded),
  so the call rests on the clone-controlled evidence, not the signature tail.
- **Induction not independently testable** here (no real time course; within-clone drift along the
  defining contrast is circular). **Origin call: `pre_existing`** — and honestly bounded to what a
  twin/endpoint barcoded design can resolve.

Note the loader had to **split the transcriptome from the barcodes** (the 153k Lin features would
otherwise corrupt normalisation/HVG/DE) — a reminder that "verify before ingest" includes reading the
feature table, not just the sample sheet.

---

## 5. The payoff — divergence across indications

The same module, same vocabulary, run per dataset. `programs_all.parquet` (served to the app's
*cross-indication divergence* panel) currently reads:

| system | dataset | drug / platform | design | **origin call** |
|---|---|---|---|---|
| EGFR-NSCLC | GSE150949 | osimertinib · 10x + Watermelon | time course **+ lineage** | **mixed** — induced program on a heritable substrate |
| EGFR-NSCLC | GSE149383 | erlotinib · Drop-seq | time course | **induced** (replicates the program; fate layer not testable) |
| BRAF-melanoma | GSE279162 | dab/tram · 10x + FateMap | endpoint **+ lineage** | **pre_existing** — heritable fate + primed precursors |
| BRAF-melanoma | GSE108383 | BRAFi · Fluidigm | endpoint only | **unresolved** (design cannot decompose origin) |

Three kinds of divergence are now visible, and all are honest:

1. **A convergent substrate.** *Both* anchors show **heritable fate**: clone identity explains a
   gate-controlled, permutation-significant share of late-cell escape-score variance (EGFR R² ≈ 0.31,
   melanoma R² ≈ 0.14, both p ≈ 0). Escape is **not** purely stochastic in either indication — which
   state a cell reaches is partly written in its lineage. That shared finding is itself a result.
2. **A real biological difference, bounded by testability.** Where there is a time course (EGFR), the
   escape *program* is demonstrably **induced** (pseudotime↔real-time, replicated across two drugs +
   platforms) on top of that heritable substrate → **mixed**. The melanoma FateMap design has **no
   time course**, so induction is untestable there; what it *can* test — a primed precursor population —
   is **positive** → **pre_existing**. The labels diverge partly because the indications differ and
   partly because the designs resolve different axes. Saying which is which, explicitly, is the point.
3. **Methodological.** What a dataset can resolve is a result. The same WM989 system underpowered
   (GSE108383, 327 cells, endpoint) returns **unresolved**; properly powered and barcoded (GSE279162)
   it returns **pre_existing**. Surfacing that — rather than reporting the 327-cell version as a
   finding — is the credibility argument for the platform.

The headline question — *do escape states converge, or is every story idiosyncratic?* — is therefore
answered **by origin**, not gene list alone: a **shared heritable substrate** with **indication-specific
and design-bounded** induced contributions. Strengthening the arm (an independent barcoded EGFR time
course — GSE260499; a BRAFi persister *time course* to test melanoma induction directly; the
melanoma-ICB scTCR layer for **clonal replacement vs reinvigoration**) is the Phase-3/4 program.

---

## 6. Limits & controls (carried into every claim)

- **Batch ≠ biology.** Convergence/concordance ships with integration diagnostics + negative controls.
- **Pseudoreplication.** Per-cell p-values are optimistic; prefer clone-level and pseudobulk statistics.
- **Barcode collisions.** Heritability assumes a high-complexity library (sharing a barcode ≈ clonal);
  state and check clone-size and complexity.
- **Velocity / mutations** need data this layer often lacks (spliced counts; raw reads/DNA) — report
  as data-limited, never as absence of the mechanism.

---

## 7. Mapping to PLAN.md

This does **not** restructure the phases — it sharpens the analysis modules:
- **Phase 2/3** (per-system spine): add the mechanism-origin module after annotation; emit
  `programs.parquet` + `clones.parquet` per system.
- **Phase 4** (concordance): compare `programs.parquet` across systems **by origin**; this is the
  scientific backbone, with controls.
- **Phase 5** (multimodal/ICB): the microenvironmental/clonal arm (scTCR replacement-vs-reinvigoration,
  spatial niches) populates the same `origin` vocabulary.
