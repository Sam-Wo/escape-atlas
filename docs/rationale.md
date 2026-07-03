# Project Rationale: A Single-Cell Atlas of Therapy Resistance

*Working title: **ESCAPE** — Escape States in Cancer After Pressure of Exposure*
*A public, GitHub-hosted, precomputed analytical resource on how tumors survive and escape therapy.*

---

## 1. Thesis in one paragraph

When a cancer drug stops working, tumor cells don't just "become resistant" — they transit through definable transcriptional states, from sensitive, through a drug-tolerant persister bottleneck, to stable resistance. Each published study captures this in one cancer / one drug / one cohort, and the field has no resource that lets you ask the obvious cross-cutting question: **do escape states converge across cancers and drugs, or is every resistance story idiosyncratic?** Existing single-cell portals are organized by *cancer type* or *cell type*; perturbation databases are organized by *cell-line experiment*. Nobody has organized the public data around the **biology of escape itself** — the sensitive → persister → resistant axis — with cross-study concordance testing and a multimodal (RNA + protein + spatial) layer. That is the niche. It is analytically hard in exactly the ways that demonstrate real skill, and it is buildable on a homelab with near-zero hosting cost because all the expensive computation happens once, offline, and only lightweight derived artifacts get served.

---

## 2. The clinical problem: standard of care and where resistance bites

Resistance is not a side issue in oncology — for the most successful modern therapies it is the *defining* limit on benefit. Two therapeutic classes give the highest-value, best-documented resistance stories.

### 2.1 Targeted therapy (oncogene-addicted tumors)

These are the cleanest systems because there is a defined molecular target, a defined drug, and a near-inevitable relapse — which makes "before vs after" biologically interpretable.

- **EGFR-mutant NSCLC** is the textbook case. Osimertinib is first-line standard of care for exon-19/L858R EGFR-mutant advanced disease, yet median progression-free survival is only around **18.9 months** — relapse is treated as inevitable, not exceptional. Resistance splits into *on-target* (e.g. C797S, target amplification) and *off-target* mechanisms (MET amplification, histologic transformation to small-cell, EMT, bypass-pathway activation such as BRAF, KRAS, HER2). Across TKI generations, first-line median PFS sits roughly in the 8–14 month range.
- **BRAF V600-mutant melanoma** under BRAF + MEK inhibition is the second canonical system, with a rich literature on reversible *drug-tolerant* states preceding stable resistance.
- The unifying biology is the **drug-tolerant persister (DTP)** cell: a small, often slow-cycling subpopulation that survives the initial cytotoxic hit, frequently via a non-genetic, reversible transcriptional adaptation, and seeds eventual relapse. This is *precisely* the rare-subpopulation phenomenon that bulk RNA-seq averages away and single-cell resolves — the core reason single-cell is the right modality for this question.

### 2.2 Immunotherapy (immune checkpoint blockade)

Higher-dimensional and messier, because resistance lives in the *tumor microenvironment*, not just the cancer cell — which is exactly why multimodal data matters here.

- Response is the exception, not the rule: a large fraction of patients show **primary (innate) resistance** — roughly 40–65% on PD-1 monotherapy and the majority on anti-CTLA-4 fail to respond — and many initial responders later acquire resistance.
- The landmark single-cell findings are about *dynamics*: Yost et al. profiled ~79,000 cells from basal/squamous carcinoma before and after anti-PD-1 and showed **clonal replacement** — post-treatment exhausted CD8⁺ T cells are largely *new* clones recruited from outside the tumor, not reawakened residents. Jerby-Arnon et al. defined a cancer-cell-intrinsic program driving T-cell exclusion and checkpoint resistance. A pan-cancer T-cell atlas later linked a shared *stress-response* T-cell state to resistance across 16 cancer types.
- These are the highest-prestige reference points in the field, and they're all built on public paired/longitudinal cohorts — i.e. data you can actually get.

### 2.3 Where to aim (highest-value targets)

| System | Drug class | Why it's a strong anchor |
|---|---|---|
| **EGFR NSCLC** | Osimertinib (TKI) | Cleanest sensitive→persister→resistant axis; multiple public paired datasets; DTP biology canonical |
| **BRAF melanoma** | BRAFi + MEKi | Best-studied non-genetic persister/plasticity story; cell-line + patient + spatial data all exist |
| **Melanoma ICB** | anti-PD-1 / anti-CTLA-4 | Best multimodal (CITE-seq + spatial) resistance data; TME-centric resistance |

**Recommendation:** anchor the MVP on **one targeted-therapy system** (EGFR NSCLC *or* BRAF melanoma) because the escape trajectory is cleanest and most legible, then add the ICB/TME layer as the multimodal showcase in a second phase.

---

## 3. The scientific gap — i.e. the actual question worth building around

The product is a **question**, not a viewer. Concretely:

1. **Convergence:** Across different cancers and different drugs, do surviving cells land in a *shared* persister/escape transcriptional state, or are escape routes private to each system? (Spatial-transcriptomics work using consensus NMF has begun finding recurrent resistance *programs* shared across cell lines — but no public tool lets a user interrogate this across studies.)
2. **Cross-study reproducibility:** Does a persister signature derived in Study A light up the persister cells in Study B? This concordance test is the scientific backbone and the thing that separates a real analysis from a pretty UMAP.
3. **Cell-intrinsic vs microenvironmental:** For ICB, is resistance written in the cancer cell, the T-cell compartment, or the spatial architecture between them?

No existing public resource is organized to answer these. That's the whole opportunity.

---

## 4. Competitive landscape

Three buckets exist. None occupies the niche.

**A. General tumor single-cell browsers** — *TISCH/TISCH2* (≈190 datasets, ~6M cells, 50 cancer types; only ~17 datasets are immunotherapy-treated and resistance is not the organizing axis), *CELLxGENE*, *UCSC Cell Browser*, *Single Cell Portal* (Broad), *CancerSEA*, *Single Cell Expression Atlas* (EMBL-EBI).
→ Organized by cancer type / cell type. Powerful, but they answer "what cells are in this tumor," not "how do cells escape this drug." Resistance is invisible as a first-class concept.

**B. Single-cell perturbation databases** — *PerturBase* (~122 datasets), *scPerturb* (harmonized), *PerturbSeq.db* (189 datasets / 77 studies).
→ Built around *cell-line* CRISPR / chemical perturbation experiments. Excellent for mechanism-of-action screens, but they are not clinical: no paired patient pre/post biopsies, no persister-trajectory framing, no microenvironment.

**C. Individual papers** — each lands one system beautifully (one cancer, one drug, one cohort) and stops there. The cross-study synthesis only exists inside narrative review articles, never as an interactive, reproducible tool.

**The unoccupied niche:** a *resistance-question-organized*, *cross-study-harmonized*, *multimodal-aware* analytical resource that treats the sensitive→persister→resistant axis as the primary organizing principle and ships the concordance tests, not just the embeddings. This sits in the white space between B (right framing, wrong setting — cell lines) and A (right setting, wrong framing — no resistance axis).

---

## 5. Datasets

Real, public, and grouped by the role they'd play. **Accessions below are drawn from the literature and should each be verified directly on GEO before ingestion** — some are re-analyses citing the original deposit, and exact sample composition needs confirming.

### 5.1 Targeted-therapy persister / resistance (the spine)

| Accession | System | Role |
|---|---|---|
| `GSE149383` | EGFR NSCLC, erlotinib persisters (Aissa et al.) | Time-course of drug-tolerance establishment |
| `GSE150949` | PC9 NSCLC, osimertinib, ~8,139 cycling cells | Cycling-persister dynamics |
| `GSE153183` | Paired parental ↔ TKI-induced persister | Clean sensitive/persister contrast |
| `GSE198672` | EGFR-mutant LUAD patient-derived xenograft DTP | In-vivo persister + stromal adaptation |
| `GSE108383` | BRAF V600E melanoma (A375, 451Lu) + BRAFi | Cross-mutation melanoma persister axis |

### 5.2 Patient immunotherapy cohorts (paired / longitudinal)

- **Yost et al.** — BCC/SCC, ~79k cells, scRNA + scTCR before/after anti-PD-1 (clonal replacement).
- **Sade-Feldman et al. (2018)** — melanoma ICB responders vs non-responders; defines predictive T-cell states.
- **Bassez et al.** — breast cancer anti-PD-1 on neoadjuvant chemo, pre/post fine-needle biopsies.
- **Jerby-Arnon et al. (2018)** — melanoma cancer-cell resistance program + matched spatial protein.
- Pan-cancer T-cell atlas (16 cancer types) linking a stress-response T-cell state to resistance — useful as an external concordance reference.

### 5.3 Multimodal layer (the differentiator)

- **CITE-seq + 40-plex PhenoCycler/CODEX, longitudinal melanoma ICB** (Cell Reports 2024): innate vs acquired resistance vs response, aligning transcriptome + surface protein + spatial in the *same* patients — emergence of MITF⁺SPARCL1⁺ and CENPF⁺ subclones post-therapy. This single study is a near-ideal multimodal showcase.
- **GeoMx / DSP spatial + CyCIF** melanoma resistance cohorts (cell-intrinsic resistance programs mapped in tissue, with cNMF shared-program analysis).
- **Visium / Visium HD spatial** paired pre/post cohorts (e.g. ESCC responder vs non-responder) for the spatial-architecture story.

### 5.4 Harmonization substrate

- **CELLxGENE Census** for already-harmonized pulls where overlap exists (reduces integration burden for shared cell types).
- Targeted GEO/ArrayExpress deposits for the resistance-specific studies Census won't have.

---

## 6. Multimodal integration plan

Layer modalities by what each uniquely adds, rather than collecting them for their own sake:

- **scRNA-seq** — the spine. State definition, trajectory, differential abundance.
- **scTCR-seq** (where paired) — clonal dynamics; the only way to distinguish *replacement* from *reinvigoration* in the immune compartment.
- **CITE-seq surface protein** — validates RNA-defined states at the protein level and grounds them in druggable surface markers.
- **Spatial (Visium / GeoMx / CODEX)** — answers whether resistant states are organized in tissue (e.g. immune-excluded niches), which dissociated single-cell data structurally cannot.

Integration philosophy: keep modalities in *register per patient/study* and test whether a state defined in one modality is recoverable in another — that cross-modal concordance is itself a result, not just plumbing.

---

## 7. MVP scope (apply "niche depth beats breadth" to yourself)

Do **not** try to harmonize everything at launch. MVP =

1. **One anchor system** (EGFR NSCLC *or* BRAF melanoma), 3–5 datasets, deep.
2. The **sensitive → persister → resistant** trajectory, fully worked.
3. **One cross-study concordance test** (does Study A's persister signature score Study B's persister cells?).
4. A clean, interactive, statically-hosted front end.

Then expand outward: more datasets in the same system → a second system → the ICB/multimodal layer → the cross-cancer convergence question.

---

## 8. Technical architecture (why the homelab constraint disappears)

Single-cell *sounds* like the heavy option but is ideal for **precompute-and-serve-static**:

- **Offline, in the homelab (one-time, heavy):** ingestion, QC, integration/batch correction, clustering, differential abundance, trajectory, signature scoring, pseudobulk DE. Stack: `scanpy` / `scvi-tools` / `Harmony` / `decoupler`, plus `Milo` or `scCODA` for differential abundance and `pertpy` for perturbation-style analysis.
- **The outputs are tiny:** UMAP/embedding coordinates, cluster labels, marker tables, composition tables, signature scores → a few MB of parquet/arrow per dataset.
- **Serve statically** (GitHub Pages / Cloudflare Pages), with all interactivity **client-side**: `deck.gl` for the embedding (handles hundreds of thousands of points), Observable Plot / Vega-Lite for everything else. Optionally Vitessce for the multimodal/spatial views.
- **Cost ≈ zero, live compute ≈ zero.** The expensive work never touches the served site. This *also* sidesteps the "no high server cost" and "limited live compute" constraints entirely.

Repo structure suggestion: `pipeline/` (reproducible offline notebooks/scripts) → `data/derived/` (committed lightweight artifacts) → `app/` (static front end). The reproducible pipeline *is* part of the portfolio value — it shows the work, not just the result.

---

## 9. Analytical modules (where the skill shows)

1. **Differential abundance** — "which states expand under treatment" via Milo/scCODA. Poorly served by existing browsers; immediately legible to a domain reviewer.
2. **Trajectory / state transition** — sensitive → persister → resistant, with pseudotime and (cell-line data permitting) RNA velocity.
3. **Cross-study signature concordance** — the scientific backbone: score signatures derived in one study against cells in another.
4. **Pseudobulk DE** — connects single-cell findings back to the bulk-transcriptomics world (your wheelhouse) and provides an independent validation axis.
5. **(Phase 2) Multimodal concordance** — RNA state ↔ surface protein ↔ spatial niche.

---

## 10. Audience positioning

You don't have to choose. The analytical core is industry-credible (a target-discovery or translational team immediately sees why cross-study persister harmonization is hard and valuable), while the top-level narrative — *"why cancer drugs stop working, seen one cell at a time"* — is legible to a general scientific audience. Build sophisticated underneath, legible on top. For the *employer* evaluation specifically, the differential-abundance + concordance modules are the things a domain hire will recognize as non-trivial.

---

## 11. Hard parts / honest risks

- **Cross-study batch effects are the real adversary.** Convincing a skeptical reviewer that a "shared persister state" is biology and not a residual batch artifact is *the* scientific challenge. This difficulty is also the moat — handling it well is what makes the project not a class project. Plan explicit negative controls and integration diagnostics, and be upfront about uncertainty in the UI.
- **Accession drift / provenance** — verify every GEO accession's actual contents before ingesting; secondary-citation accessions are sometimes mislabeled.
- **Scope creep** — the convergence question is seductive; resist building it before one system is airtight.
- **Licensing** — check per-dataset reuse terms (some are CC BY-NC-ND); cite originators prominently and link raw deposits rather than redistributing.

---

## 12. Open decisions (to resolve before building)

1. **MVP anchor:** EGFR NSCLC (cleanest trajectory, strong cell-line + patient data) vs BRAF melanoma (best non-genetic plasticity story, best spatial data). Pick one.
2. **Harmonization appetite:** full cross-study integration from day one, vs a leaner "one deep dataset, beautifully analyzed" v0 that defers the integration slog.
3. **Multimodal in MVP or Phase 2:** RNA-only spine first is the safer build; multimodal is the stronger differentiator but heavier.

---

## Key sources

- Osimertinib resistance / EGFR NSCLC SoC: oaepublish.com/articles/cdr.2025.140 ; PMC8471192 ; MedComm 2024 (onlinelibrary.wiley.com/doi/full/10.1002/mco2.694)
- Melanoma resistance (ICB + targeted): PMC11555183
- DTP biology: PMC9856371 ; JTO GSE198672 (jto.org)
- Yost clonal replacement / paired ICB: Nat Med 2019 (via PMC review s13045-025-01722-1)
- Jerby-Arnon resistance program; pan-cancer T-cell stress state: Nature Medicine s41591-023-02371-y
- Multimodal: Cell Reports 2024 (sciencedirect S2211124724007204) ; GeoMx melanoma (pubmed 39005406)
- Competitor portals: TISCH2 (academic.oup.com/nar/article/51/D1/D1425) ; PerturBase (academic.oup.com/nar/article/53/D1/D1099) ; scPerturb ; PerturbSeq.db
- Tooling: pertpy (Nature Methods s41592-025-02909-7)
- Persister datasets: GSE149383, GSE150949, GSE153183, GSE108383, GSE198672

*All factual claims paraphrased from the cited sources; verify accessions on GEO before ingestion.*
